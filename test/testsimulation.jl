include("../scripts/simulation/FastSim.jl")
using .FastSim, Test, Random, LinearAlgebra, Statistics, TOML, QuadGK
const F=FastSim
@testset "Lorentz kinematics, Jacobian, fit" begin
    rng=MersenneTwister(91);
    cfg=TOML.parsefile(joinpath(@__DIR__, "../scripts/simulation/nominal.toml"))
    for i = 1:100
        v=F.p4(F.V3(randn(rng, 3)...), F.MD);
        a, b=F.twobody(rng, v, F.MK, F.MPI)
        @test maximum(abs.(a+b-v))<1e-12
        @test abs(F.mass(a)-F.MK)<1e-12
        u=F.params(a, -1.0);
        J=F.jacobian(u, sign(a[3]))
        for k = 1:3
            h=1e-6*max(abs(u[k]), 1e-3);
            d=zeros(3);
            d[k]=h
            @test isapprox(
                J[:, k],
                (F.cart(u+d, sign(a[3]))-F.cart(u-d, sign(a[3])))/(2h);
                rtol = 1e-6,
                atol = 1e-7,
            )
        end
        ar, Ca, _, _, _, _=F.smear(rng, a, -1.0, F.MK, cfg["resolution"]);
        br, Cb, _, _, _, _=F.smear(rng, b, 1.0, F.MPI, cfg["resolution"])
        af, bf, ok, chi, _, res=F.fit(ar, br, Ca, Cb)
        @test ok && res<1e-9 && chi>=0
        x=vcat(F.p3(af), F.p3(bf));
        x0=vcat(F.p3(ar), F.p3(br));
        C=zeros(6, 6);
        C[1:3, 1:3]=Ca;
        C[4:6, 4:6]=Cb
        _, g=F.constraint(x);
        station=C\(x-x0);
        lam=dot(station, g)/dot(g, g)
        @test norm(station-lam*g)/max(norm(station), 1.0)<1e-4
    end
end
@testset "Dalitz normalization and identical D symmetry" begin
    channels, amp=F.loadmodel();
    ch=channels[1].channel;
    rng=MersenneTwister(712)
    rows=[]
    for e in [-2.0, -0.3592, 0.2, 2.0]
        M=F.e2m(e);
        rho=F.ρ_thr(channels[1], e)
        lo=(F.MPI+F.MD)^2;
        hi=(M-F.MD)^2
        integral=quadgk(lo, hi; rtol = 3e-5) do s
            l, h=F.bounds(s, M)
            quadgk(
                t->real(F.X2DDpi.decay_matrix_element_squared(ch, M*M, s, t)),
                l,
                h;
                rtol = 1e-5,
            )[1]
        end
        direct=integral[1]/(128π^3*M*M)
        @test isapprox(direct, rho; rtol = 0.003)
        w=Float64[];
        diff=Float64[]
        for i = 1:20000
            a, b, p, wi, s, t=F.dalitz(rng, M, ch, rho);
            push!(w, wi);
            push!(diff, wi*(s-t))
            if i<=10
                @test abs(F.mass(a+p)^2-s)<1e-10
                @test abs(F.mass(b+p)^2-t)<1e-10
            end
        end
        @test abs(mean(w)-1)<6std(w)/sqrt(length(w))+0.003
        @test abs(mean(diff))<6std(diff)/sqrt(length(diff))
        push!(
            rows,
            Dict(
                "e_MeV"=>e,
                "rho_cache"=>rho,
                "rho_quadrature"=>direct,
                "weight_mean"=>mean(w),
                "weight_mean_error"=>std(w)/sqrt(length(w)),
            ),
        )
    end
    @test length(rows)==4
end
@testset "Large boosts and nearly transverse tracks" begin
    rng=MersenneTwister(192);
    cfg=TOML.parsefile(joinpath(@__DIR__, "../scripts/simulation/nominal.toml"))
    v1=F.p4(F.V3(0.02, 0.01, 0.01), F.MD);
    v2=F.p4(-F.p3(v1), F.MD)
    total=v1+v2;
    parent=F.p4(F.V3(35.0, 5.0, 4800.0), F.mass(total))
    @test maximum(
        abs.(F.boostto(v1, parent, F.mass(total))+F.boostto(v2, parent, F.mass(total))-parent),
    )<1e-8
    for pz in [1e-3, 1e-5, 1e-7, 1e-9]
        v=F.p4(F.V3(1.0, 2.0, pz), F.MPI);
        _, C, _, _, _, reg=F.smear(rng, v, 1.0, F.MPI, cfg["resolution"])
        @test norm(C-C') <= 10eps(Float64)*tr(C)
        @test isposdef(Symmetric(C))
        @test reg<=1e-12*tr(C)
    end
end

include("testsimulation_analysis.jl")
