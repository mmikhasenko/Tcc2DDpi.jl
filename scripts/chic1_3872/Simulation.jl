module Chic1Sim
include("../simulation/FastSim.jl")
using .FastSim, X2DDpi, Random, LinearAlgebra, TOML, JSON, SHA
const F = FastSim
const REPO = F.REPO
const CONFIG = joinpath(@__DIR__, "config.toml")
const BRANCHES = vcat(["event", "weight", "M_true", "s_D1pi", "s_D2pi", "fit_ok",
                       "chi2_1", "chi2_2"],
    ["$(name)_$(axis)" for name in ("D1_true", "D2_true", "pi0_true", "D1_raw", "D2_raw", "D1_fit", "D2_fit") for axis in ("px", "py", "pz", "E")])

"""Equal-sign neutral D* bands; particle order is (pi0, D0, anti-D0)."""
function channel(cfg)
    r = BW(m=cfg["dstar_mass"], Γ=cfg["dstar_width"])
    πDD((m1=mπ⁰, m2=mD⁰, m3=mD⁰), r, r)
end
samplepath(name) = dirname(name) in ("", ".") ? joinpath(REPO, "results/chic1_3872", name) : abspath(name)

function generate(n, out; cfg=TOML.parsefile(CONFIG))
    n > 0 || throw(ArgumentError("Event count must be positive"))
    any(isfile, (out*".bin", out*".json")) && error("Sample already exists: $out")
    M = cfg["parent_mass"]
    M > 2mD⁰+mπ⁰ || error("Parent mass must be above threshold")
    cfg["dstar_width"] > 0 || error("D* width must be positive")
    ch = channel(cfg)
    rho = ρ_thr(ch, M) # absolute mass in GeV, no Tcc threshold-energy conversion
    isfinite(rho) && rho > 0 || error("Invalid Dalitz normalization")
    rng = MersenneTwister(cfg["seed"])
    sumw = sumw2 = maxcons = maxfit = maxshell = 0.0
    failures = 0
    mkpath(dirname(out))
    open(out*".bin", "w") do io
        for i in 1:n
            d1, d2, pi0, w, s, t = F.dalitz(rng, M, ch, rho;
                pion_mass=mπ⁰, resonance_mass=cfg["dstar_mass"], resonance_width=cfg["dstar_width"])
            maxcons = max(maxcons, maximum(abs.(d1+d2+pi0-F.V4(0,0,0,M))))
            parent = F.production(rng, M, cfg["production"])[1]
            d1, d2, pi0 = map(v -> F.boostto(v, parent, M), (d1,d2,pi0))
            # D0 -> K- pi+, anti-D0 -> K+ pi-. Only charged daughters are smeared.
            truth = (F.twobody(rng, d1, F.MK, F.MPI)..., F.twobody(rng, d2, F.MK, F.MPI)...)
            charges = (-1.0, 1.0, 1.0, -1.0)
            rec = [F.smear(rng, truth[j], charges[j], (F.MK,F.MPI,F.MK,F.MPI)[j], cfg["resolution"]) for j in 1:4]
            f1 = F.fit(rec[1][1],rec[2][1],rec[1][2],rec[2][2])
            f2 = F.fit(rec[3][1],rec[4][1],rec[3][2],rec[4][2])
            ok = f1[3] && f2[3]
            failures += !ok
            maxfit = max(maxfit, f1[6], f2[6])
            maxcons = max(maxcons, maximum(abs.(sum(truth)+pi0-parent)))
            maxshell = max(maxshell, abs(F.mass(pi0)-mπ⁰), abs(F.mass(d1)-mD⁰), abs(F.mass(d2)-mD⁰))
            vectors = (d1,d2,pi0,rec[1][1]+rec[2][1],rec[3][1]+rec[4][1],f1[1]+f1[2],f2[1]+f2[2])
            row = vcat(Float64[i,w,M,s,t,ok,f1[4],f2[4]], reduce(vcat, vectors))
            all(isfinite,row) && w >= 0 || error("Invalid event $i")
            write(io, htol.(reinterpret(UInt64,row)))
            sumw += w; sumw2 += w*w
        end
    end
    meta = Dict("events"=>n, "branches"=>BRANCHES, "config"=>cfg,
        "format"=>"row-major little-endian float64", "schema_version"=>1,
        "decay"=>"X(3872) -> D0 anti-D0 pi0", "relative_band_sign"=>1,
        "mass_measure"=>"fixed mass; no parent lineshape", "selection"=>"all events; no cuts",
        "rho"=>rho, "weight_mean"=>sumw/n, "effective_events"=>sumw^2/sumw2,
        "fit_failures"=>failures, "max_fit_constraint_GeV"=>maxfit,
        "max_conservation_GeV"=>maxcons, "max_mass_shell_GeV"=>maxshell,
        "julia_version"=>string(VERSION),
        "source_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in
            [@__FILE__, joinpath(REPO,"scripts/simulation/kinematics.jl"),
             joinpath(REPO,"scripts/simulation/reconstruction.jl"),
             pathof(X2DDpi.xDDPhaseSpace)]))
    open(io -> JSON.print(io,meta,2), out*".json", "w")
    failures == 0 && maxfit < 1e-7 && maxcons < 1e-6 && maxshell < 1e-6 || error("Sample validation failed; see metadata")
    meta
end

function readsample(stem)
    meta = JSON.parsefile(stem*".json")
    bytes = read(stem*".bin")
    length(bytes) == 8length(meta["branches"])*meta["events"] || error("Truncated or inconsistent sample")
    values = reshape(reinterpret(Float64,ltoh.(reinterpret(UInt64,bytes))), length(meta["branches"]), :)
    Dict(name=>vec(values[i,:]) for (i,name) in enumerate(meta["branches"])), meta
end
end
