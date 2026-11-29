using Test, Random, Statistics, FHist
include("../scripts/simulation/Analysis.jl")
@testset "Weighted analysis conventions" begin
    x=[-1.0, 0.0, 0.5, 1.0, 2.0, 3.0];
    w=[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    h=Analysis.histogram(x, w, [0.0, 1.0, 2.0])
    @test bincounts(h)==[5.0, 9.0]
    @test h.sumw2==[13.0, 41.0]
    s=Analysis.stats([1.0, 2.0, 3.0], ones(3))
    @test s["mean"]==2.0
    @test s["rms"]≈sqrt(2/3)
    @test s["median"]≈1.5 # matches interpolation through weighted cumulative sums
    @test s["effective_events"]==3
    e, se=Analysis.efficiency(Bool[1, 0, 1, 0], ones(4))
    @test e==0.5
    @test se==0.25
    @test Analysis.smooth(ones(20))≈ones(20)
    @test Analysis.smooth(collect(1.0:20.0))≈reverse(Analysis.smooth(collect(20.0:-1.0:1.0)))
    @test Analysis.bootstrap(
        collect(1.0:100.0),
        ones(100),
        collect(0.0:10.0:100.0),
    )==Analysis.bootstrap(collect(1.0:100.0), ones(100), collect(0.0:10.0:100.0))
    rng=MersenneTwister(37);
    draws=[Analysis.poisson1(rng) for _ = 1:100000]
    @test abs(mean(draws)-1)<0.015
    @test abs(var(draws)-1)<0.025
end

@testset "Native stream and reproducibility" begin
    cfg=TOML.parsefile(joinpath(@__DIR__, "../scripts/simulation/nominal.toml"))
    mktempdir() do dir
        cfg["e_min"]=-0.5;
        cfg["e_max"]=-0.2;
        cfg["e_step"]=0.01
        first=joinpath(dir, "first");
        second=joinpath(dir, "second")
        F.generate(200, cfg, first; cache = joinpath(dir, "cache"))
        F.generate(200, cfg, second; cache = joinpath(dir, "cache"))
        @test read(first*".bin")==read(second*".bin")
        a=Analysis.read_events(first; branches = nothing)
        @test size(a)==(200, 219)
        @test eltype(a.pass_nominal)==Bool
        @test all(isfinite, Matrix(a))
        @test all(a.weight .>= 0)
        @test a.pass_nominal==a.pass_acceptance .& a.pass_tracks .& a.pass_bachelor .& a.pass_D .&
                              a.pass_mass .& a.pass_Dpi .& a.fit_ok
        @test_throws ErrorException F.generate(200, cfg, first; cache = joinpath(dir, "cache"))
        # Cache keys react to both settings and saved model contents.
        changed=deepcopy(cfg);
        changed["delta_m0"]+=0.01
        @test F.cachekey(cfg, F.DEFAULT_MODEL)!=F.cachekey(changed, F.DEFAULT_MODEL)
        model=joinpath(dir, "model.json");
        write(model, read(F.DEFAULT_MODEL, String)*"\n")
        @test F.cachekey(cfg, F.DEFAULT_MODEL)!=F.cachekey(cfg, model)
    end
end
