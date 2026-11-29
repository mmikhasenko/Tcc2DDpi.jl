function loadmodel(path = DEFAULT_MODEL)
    data = readjson(path)
    channels = interpolated.(d2nt.(data["ichannels"]))
    channels, Amplitude(Tuple(channels), zero)
end

function cachekey(cfg, model)
    # Include model contents and both physics implementations, not just the grid.
    sources = String[]
    for mod in (X2DDpi, X2DDpi.xDDPhaseSpace)
        dir = dirname(pathof(mod))
        append!(sources, sort(filter(p -> endswith(p, ".jl"), readdir(dir; join = true))))
    end
    parts = [read(model, String), string(VERSION), "linear-density-v2"]
    append!(parts, read.(sources, String))
    append!(parts, string.([cfg[k] for k in ("e_min", "e_max", "e_step", "delta_m0")]))
    append!(parts, string.([get(cfg,k,nothing) for k in ("tail_start", "tail_step")]))
    bytes2hex(sha256(join(parts, '\n')))
end

function maketable(cfg, channels, amp; model = DEFAULT_MODEL, cache = DEFAULT_CACHE)
    lo, hi, step = (cfg[k] for k in ("e_min", "e_max", "e_step"))
    lo < hi && step > 0 || error("Invalid mass grid")
    e2m(lo) > 2MD + MPI || error("Mass grid must lie above the three-body threshold")
    tail_start=get(cfg,"tail_start",hi)
    tail_step=get(cfg,"tail_step",step)
    lo < tail_start <= hi && tail_step > 0 || error("Invalid tail grid")
    isapprox((tail_start-lo)/step,round((tail_start-lo)/step);atol=1e-8) || error("Fine step must divide the peak interval")
    mkpath(cache)
    file = joinpath(cache, "lineshape_" * cachekey(cfg, model) * ".txt")
    if isfile(file)
        table = readdlm(file)
        return table[:, 1], table[:, 2], table[:, 3]
    end
    es = collect(range(lo,tail_start;step))
    if tail_start < hi
        append!(es,collect(range(tail_start+tail_step,hi;step=tail_step)))
        es[end]<hi && push!(es,hi)
    end
    rho = ρ_thr.(Ref(channels[1]), es)
    # The subtraction at the pole is independent of the sampled mass.
    subtraction=sum(real(X2DDpi.dispersive(ch,cfg["delta_m0"])) for ch in amp.ik)
    intensity=similar(rho)
    Threads.@threads for i in eachindex(es)
        den=subtraction-sum(X2DDpi.dispersive(ch,es[i]) for ch in amp.ik)+amp.corrections(es[i])
        intensity[i]=rho[i]/abs2(den)
    end
    all(isfinite, intensity) && all(>(0), intensity) ||
        error("Non-positive or non-finite intensity")
    # Atomic publication avoids a partially written cache after interruption.
    tmp, io = mktemp(cache)
    try
        writedlm(io, hcat(es, rho, intensity));
        close(io)
        mv(tmp, file; force = true)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
    es, rho, intensity
end

"""Build immutable shared sampling inputs once before generating multiple batches."""
function prepare(cfg;model=DEFAULT_MODEL,cache=DEFAULT_CACHE)
    channels,amp=loadmodel(model)
    em,rho,intensity=maketable(cfg,channels,amp;model,cache)
    widths=haskey(cfg,"tail_step") ? diff(em) : fill(cfg["e_step"],length(em)-1)
    areas=(intensity[1:end-1].+intensity[2:end])./2
    # Retain the historical arithmetic for a uniform grid.
    haskey(cfg,"tail_step") && (areas .*= widths)
    cdf=cumsum(areas);cdf./=cdf[end]
    (channel=channels[1],em=em,intensity=intensity,cdf=cdf,widths=widths,
     model_sha256=bytes2hex(sha256(read(model))))
end
