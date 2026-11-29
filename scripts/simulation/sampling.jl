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
    parts = [read(model, String), string(VERSION), "linear-density-v1"]
    append!(parts, read.(sources, String))
    append!(parts, string.([cfg[k] for k in ("e_min", "e_max", "e_step", "delta_m0")]))
    bytes2hex(sha256(join(parts, '\n')))
end

function maketable(cfg, channels, amp; model = DEFAULT_MODEL, cache = DEFAULT_CACHE)
    lo, hi, step = (cfg[k] for k in ("e_min", "e_max", "e_step"))
    lo < hi && step > 0 || error("Invalid mass grid")
    e2m(lo) > 2MD + MPI || error("Mass grid must lie above the three-body threshold")
    isapprox((hi-lo)/step, round((hi-lo)/step); atol = 1e-8) ||
        error("Grid step must divide the interval")
    mkpath(cache)
    file = joinpath(cache, "lineshape_" * cachekey(cfg, model) * ".txt")
    if isfile(file)
        table = readdlm(file)
        return table[:, 1], table[:, 2], table[:, 3]
    end
    es = collect(range(lo, hi; step))
    rho = ρ_thr.(Ref(channels[1]), es)
    intensity = [r / abs2(denominator_I(amp, e, cfg["delta_m0"])) for (r, e) in zip(rho, es)]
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
