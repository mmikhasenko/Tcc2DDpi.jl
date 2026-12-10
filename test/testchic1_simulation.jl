using Test, Random, Statistics, QuadGK, TOML
include("../scripts/chic1_3872/Simulation.jl")
const C=Chic1Sim
const F=C.F
cfg=TOML.parsefile(C.CONFIG)
ch=C.channel(cfg); M=cfg["parent_mass"]
@testset "Neutral coherent Dalitz density" begin
    rho=C.ρ_thr(ch,M)
    lo=(F.MD+C.mπ⁰)^2; hi=(M-F.MD)^2
    integral=quadgk(lo,cfg["dstar_mass"]^2,hi;rtol=2e-5) do s
        l,h=F.bounds(s,M;pion_mass=C.mπ⁰)
        points=sort(unique([l,clamp(cfg["dstar_mass"]^2,l,h),h]))
        quadgk(t->real(C.X2DDpi.decay_matrix_element_squared(ch,M^2,s,t)),points...;rtol=1e-5)[1]
    end
    @test isapprox(integral[1]/(128π^3*M^2),rho;rtol=0.001)
    rng=MersenneTwister(78); weights=Float64[]; asym=Float64[]
    for i in 1:20000
        a,b,p,w,s,t=F.dalitz(rng,M,ch,rho;pion_mass=C.mπ⁰,
            resonance_mass=cfg["dstar_mass"],resonance_width=cfg["dstar_width"])
        push!(weights,w);push!(asym,w*(s-t))
        if i<=100
            @test maximum(abs.(a+b+p-F.V4(0,0,0,M)))<1e-10
            @test F.mass(a+p)^2 ≈ s
            @test F.mass(b+p)^2 ≈ t
            @test C.X2DDpi.decay_matrix_element_squared(ch,M^2,s,t) ≈ C.X2DDpi.decay_matrix_element_squared(ch,M^2,t,s)
            # Removing either band removes the cross term; test explicit plus sign.
            v=(s=M^2,s12=s,s13=t,msq=(C.mπ⁰^2,F.MD^2,F.MD^2))
            X=C.X2DDpi.xDDPhaseSpace
            j1=X.Jᴵ(s,ch.R12); j2=X.Jᴵ(t,ch.R13)
            expected=X.f²/12*(X.A(v)*abs2(j1)+X.B(v)*abs2(j2)+2X.C(v)*real(j1*conj(j2)))
            @test real(X.decay_matrix_element_squared(ch,M^2,s,t)) ≈ real(expected)
            # Independent spin contraction from generated four-vectors, without A/B/C.
            # Q is the D* transverse decay current. In the parent rest frame,
            # summing its three spatial components sums the parent polarizations.
            mdot(u,v)=u[4]*v[4]-sum(u[1:3].*v[1:3])
            q1=a+p; q2=b+p
            Q1=a-q1*(mdot(q1,a)/mdot(q1,q1))
            Q2=b-q2*(mdot(q2,b)/mdot(q2,q2))
            current=j1*Q1+j2*Q2
            spin_sum=X.f²/12*sum(abs2,current[1:3])
            @test isapprox(real(expected),spin_sum;rtol=1e-7,atol=1e-10)
            # Rebuild the currents after a common boost; contract with the
            # covariant parent polarization projector -g + P P / M^2.
            beta=F.V3(0.2,-0.3,0.7)
            ab,bb,pb=map(vv->F.boost(vv,beta),(a,b,p))
            P=ab+bb+pb
            qb1=ab+pb; qb2=bb+pb
            Qb1=ab-qb1*(mdot(qb1,ab)/mdot(qb1,qb1))
            Qb2=bb-qb2*(mdot(qb2,bb)/mdot(qb2,qb2))
            @test abs(mdot(qb1,Qb1))<1e-12
            @test abs(mdot(qb2,Qb2))<1e-12
            Jb=j1*Qb1+j2*Qb2
            boosted_sum=X.f²/12*real(-mdot(Jb,conj.(Jb))+abs2(mdot(P,Jb))/mdot(P,P))
            @test isapprox(spin_sum,boosted_sum;rtol=1e-7,atol=1e-10)

        end
    end
    @test abs(mean(weights)-1)<6std(weights)/sqrt(length(weights))+0.001
    @test abs(mean(asym))<6std(asym)/sqrt(length(asym))
end
@testset "Fixed parent and constrained feeddown stream" begin
    mktempdir() do dir
        out=joinpath(dir,"sample")
        meta=C.generate(200,out;cfg)
        d,_=C.readsample(out)
        @test all(==(3.872),d["M_true"])
        @test meta["fit_failures"]==0
        @test meta["max_fit_constraint_GeV"]<1e-7
        @test length(d["weight"])==200
        @test_throws ErrorException C.generate(1,out;cfg)
        C.generate(200,joinpath(dir,"repeat");cfg)
        @test read(out*".bin")==read(joinpath(dir,"repeat.bin"))
    end
end
