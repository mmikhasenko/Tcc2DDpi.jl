module Analysis
using DataFrames, FHist, Statistics, Random, JSON, Mmap
const THRESHOLD = 3.8750858
const TRACKS = ["k1", "pi1", "k2", "pi2", "bach"]
const BRANCHES = vcat(
    [
        "weight",
        "pass_nominal",
        "e_true",
        "M_true",
        "M_fit",
        "M_raw",
        "M_bach_only",
        "M_D_only",
        "D1_M_raw",
        "D2_M_raw",
        "D1_pt",
        "D2_pt",
        "parent_pt",
        "parent_y",
        "bach_p",
        "bach_pt",
        "D1pi_M_true",
        "D2pi_M_true",
        "chi2_1",
        "chi2_2",
    ],
    [n*"_eta" for n in TRACKS],
    [n*"_pull"*string(k) for k = 1:3 for n in TRACKS],
)
"""Read selected columns of the row-major Float64 stream; no ROOT dependency."""
function read_events(stem; branches = BRANCHES, limit = nothing, rows = nothing)
    stem=replace(stem, r"\.(bin|json)$"=>"")
    meta=JSON.parsefile(stem*".json")
    meta["format"] == "row-major little-endian float64" || error("Unsupported event format")
    names=meta["branches"];
    n=meta["events"];
    ncols=length(names)
    filesize(stem*".bin")==8*n*ncols || error("Event file size disagrees with metadata")
    wanted=isnothing(branches) ? names : branches
    stop=isnothing(limit) ? n : min(n, limit)
    indices=isnothing(rows) ? (1:stop) : rows
    isempty(indices) ||
        (first(indices)>=1 && last(indices)<=n) ||
        error("Event row range out of bounds")
    data=open(stem*".bin", "r") do io
        Mmap.mmap(io, Matrix{Float64}, (ncols, n))
    end
    columns=Pair[]
    for name in wanted
        j=findfirst(==(name), names)
        isnothing(j) && error("Missing branch: $name")
        vals=collect(@view data[j, indices])
        if ENDIAN_BOM != 0x04030201
            vals=reinterpret(Float64, ltoh.(reinterpret(UInt64, vals)))
        end
        if startswith(name, "pass_") || name=="fit_ok"
            all(v->v==0 || v==1, vals) || error("Invalid flag: $name")
            vals=Bool.(vals)
        end
        push!(columns, Symbol(name)=>vals)
    end
    DataFrame(columns)
end
function stats(x, w)
    isempty(x) && error("Cannot summarize an empty selection")
    sw=sum(w);
    sw>0 || error("Non-positive total weight")
    mu=sum(x .* w)/sw;
    v=sum(w .* (x .- mu) .^ 2)/sw
    ii=sortperm(x);
    xx=x[ii];
    c=cumsum(w[ii]) ./ sw
    quant(
        q,
    )=begin
        j=searchsortedfirst(c, q)
        j<=1 ? xx[1] : j>length(c) ? xx[end] : xx[j-1]+(xx[j]-xx[j-1])*(q-c[j-1])/(c[j]-c[j-1])
    end
    Dict(
        "mean"=>mu,
        "mean_se"=>sqrt(sum(w .^ 2 .* (x .- mu) .^ 2))/sw,
        "rms"=>sqrt(v),
        "sigma68"=>(quant(0.841345)-quant(0.158655))/2,
        "median"=>quant(0.5),
        "effective_events"=>sw^2/sum(abs2, w),
    )
end
function efficiency(mask, w)
    sw=sum(w);
    e=sum(w[mask])/sw
    e, sqrt(sum(w .^ 2 .* (mask .- e) .^ 2))/sw
end
# NumPy-compatible last-bin inclusion; FHist otherwise uses half-open bins.
function histogram(x, w, edges)
    h=Hist1D(; binedges = collect(edges))
    for (v, wt) in zip(x, w)
        push!(h, v==last(edges) ? prevfloat(Float64(v)) : v, wt)
    end
    h
end
function smooth(h; sigma = 2.0, radius = 8)
    ker=exp.(-(((-radius):radius) .^ 2) ./ (2sigma^2));
    ker./=sum(ker);
    n=length(h)
    [sum(ker[k+radius+1]*h[let j=i+k;
        j<1 ? 1-j : j>n ? 2n+1-j : j
    end] for k = (-radius):radius) for i = 1:n]
end
mode(h, ed)=(j = argmax(smooth(h)); (ed[j]+ed[j+1])/2)
# Exact Poisson(1) draws. Julia and NumPy use different RNG streams.
function poisson1(rng)
    k=0;
    p=rand(rng)
    while p>exp(-1)
        ;
        p*=rand(rng);
        k+=1;
    end
    k
end
function bootstrap(x, w, ed; replicas = 100, seed = 1024)
    rng=MersenneTwister(seed);
    nb=length(ed)-1
    ib=[v==last(ed) ? nb : searchsortedlast(ed, v) for v in x]
    vb=similar(w);
    h=zeros(nb);
    modes=zeros(replicas);
    widths=zeros(replicas)
    for b = 1:replicas
        fill!(h, 0.0)
        for i in eachindex(w)
            vb[i]=w[i]*poisson1(rng)
            1<=ib[i]<=nb && (h[ib[i]]+=vb[i])
        end
        sw=sum(vb);
        sw>0 || error("Empty bootstrap replicate")
        mu=sum(x .* vb)/sw
        widths[b]=sqrt(sum(vb .* (x .- mu) .^ 2)/sw);
        modes[b]=mode(h, ed)
    end
    std(modes; corrected = false), std(widths; corrected = false)
end
function variants(a)
    w=a.weight;
    nominal=a.pass_nominal
    masks=[
        "nominal"=>nominal,
        "bach_pt_300"=>nominal .& (a.bach_pt .> 0.3),
        "bach_pt_500"=>nominal .& (a.bach_pt .> 0.5),
        "bach_p_3"=>nominal .& (a.bach_p .> 3),
        "D_pt_2"=>nominal .& (a.D1_pt .> 2) .& (a.D2_pt .> 2),
        "eta_2.5_4.5"=>nominal .& reduce(
            .&,
            [(a[!, n*"_eta"] .> 2.5) .& (a[!, n*"_eta"] .< 4.5) for n in TRACKS],
        ),
    ]
    out=[(name, mask, w) for (name, mask) in masks]
    for (name, p0) in [("production_soft", 4.0), ("production_hard", 6.0)]
        # Cancel pT analytically to retain a finite ratio at pT=0.
        r=(25/p0^2) .* ((1 .+ a.parent_pt .^ 2/25) ./ (1 .+ a.parent_pt .^ 2/p0^2)) .^ 3 .*
          ((1-(1+40^2/25)^-2)/(1-(1+(40/p0)^2)^-2))
        push!(out, (name, nominal, w .* r))
    end
    out
end
function analyze(a; replicas = 100)
    w=a.weight;
    n=length(w);
    ed=collect(range(-2, 2; length = 161));
    vs=variants(a)
    report=Dict{String,Any}(
        "events"=>n,
        "weight_mean"=>mean(w),
        "weight_mean_se"=>std(w; corrected = false)/sqrt(n),
        "effective_events"=>sum(w)^2/sum(abs2, w),
        "variants"=>Dict{String,Any}(),
    )
    for (name, mask, weights) in vs
        v=weights[mask];
        x=1000 .* (a.M_fit[mask] .- THRESHOLD)
        eff, err=efficiency(mask, weights)
        d=Dict{String,Any}(
            "efficiency"=>eff,
            "efficiency_se"=>err,
            "true"=>stats(a.e_true[mask], v),
            "fit"=>stats(x, v),
            "residual_MeV"=>stats(1000 .* (a.M_fit[mask] .- a.M_true[mask]), v),
        )
        d["mode_50keV_smoothing_MeV"]=mode(bincounts(histogram(x, v, ed)), ed)
        if replicas>0
            d["mode_bootstrap_se_MeV"], d["fit"]["rms_bootstrap_se"]=bootstrap(x, v, ed; replicas)
        end
        report["variants"][name]=d
    end
    m=a.pass_nominal;
    v=w[m]
    for (branch, label) in [
        ("M_raw", "Unconstrained"),
        ("M_fit", "Mass constrained"),
        ("M_bach_only", "Bachelor only"),
        ("M_D_only", "D candidates only"),
    ]
        report[label]=stats(1000 .* (a[m, branch] .- a.M_true[m]), v)
    end
    for d in ["D1", "D2"]
        ;
        report[d*"_mass_resolution"]=stats(1000 .* (a[m, d*"_M_raw"] .- 1.86483), v);
    end
    report["pulls"]=Dict(
        string(k)=>let x=vcat([a[!, n*"_pull"*string(k)] for n in TRACKS]...);
            Dict("mean"=>mean(x), "std"=>std(x; corrected = false))
        end for k = 1:3
    )
    report
end
end
