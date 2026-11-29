include("setup.jl")
include("FastSim.jl")
mkpath(RESULTS);
mkpath(CACHE)
using .FastSim, QuadGK, Random, Statistics, DelimitedFiles, Test
F=FastSim;
channels, amp=F.loadmodel();
ch=channels[1].channel;
rng=MersenneTwister(315)
M=F.e2m(-0.3592);
rho=F.ρ_thr(channels[1], -0.3592)
ed=collect(range((F.MPI+F.MD)^2, (M-F.MD)^2, length = 31));
expected=zeros(30)
for j = 1:30
    expected[j]=quadgk(ed[j], ed[j+1]; rtol = 1e-5) do s
        l, h=F.bounds(s, M)
        quadgk(t->real(F.X2DDpi.decay_matrix_element_squared(ch, M*M, s, t)), l, h; rtol = 1e-5)[1]
    end |> first
end
expected/=sum(expected);
h=zeros(30);
h2=zeros(30)
for i = 1:100000
    _, _, _, w, s, t=F.dalitz(rng, M, ch, rho);
    j=clamp(searchsortedlast(ed, s), 1, 30);
    h[j]+=w;
    h2[j]+=w*w
end
res=(h-100000expected) ./ sqrt.(h2);
chi=sum(res .^ 2)
@test chi<65
writedlm(
    joinpath(RESULTS, "dalitz_projection.txt"),
    hcat(sqrt.(ed[1:(end-1)]), sqrt.(ed[2:end]), expected, h/100000, sqrt.(h2)/100000),
)
# Check midpoint grid convergence against direct evaluations at points within peak bins.
es, r, ints=F.maketable(F.TOML.parsefile(CONFIG), channels, amp)
errors=[]
for e in range(-0.449629, -0.250371, length = 103)
    i=clamp(searchsortedlast(es, e), 1, length(es)-1);
    pred=ints[i]+(ints[i+1]-ints[i])*(e-es[i])/(es[i+1]-es[i]);
    exact=F.ρ_thr(channels[1], e)/abs2(F.denominator_I(amp, e, -0.3592));
    push!(errors, abs(pred/exact-1))
end
F.JSON.print(
    open(joinpath(RESULTS, "theory_projections.json"), "w"),
    Dict("projection_chi2_30bins"=>chi, "max_pointwise_mass_grid_relative_error"=>maximum(errors)),
    2,
)
println("Projection chi2 = ", chi, "; peak grid maximum relative error = ", maximum(errors))

@test maximum(errors)<0.002

using Plots
fig=plot(
    (sqrt.(ed[1:(end-1)]) .+ sqrt.(ed[2:end])) ./ 2,
    expected;
    label = "Independent quadrature",
    xlabel = "m(D pi) [GeV]",
    ylabel = "Probability per bin",
)
scatter!(
    fig,
    (sqrt.(ed[1:(end-1)]) .+ sqrt.(ed[2:end])) ./ 2,
    h/100000;
    yerror = sqrt.(h2)/100000,
    label = "Weighted MC",
)
mkpath(FIGURES);
savefig(fig, joinpath(FIGURES, "theory_projection_validation.png"))
