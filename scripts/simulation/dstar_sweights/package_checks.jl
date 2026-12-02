using Distributions, DistributionsHEP, NumericalDistributions, QuadGK, Test, JSON
include("ContinuousSWeights.jl");using .ContinuousSWeights
b=Chebyshev([1.,.4],140.,150.)
@test_throws DomainError pdf(b,139.)
@test_throws DomainError pdf(b,151.)
println("Confirmed: unwrapped Chebyshev throws outside support")
bounded=truncated(b,140.,150.)
@test_throws DomainError pdf(bounded,139.)
@test_throws DomainError pdf(bounded,151.)
numerical=NumericallyIntegrable(x->1+.4*(x-145)/5,(140.,150.))
@test all(isapprox(pdf(numerical,x),pdf(bounded,x);rtol=1e-10) for x in 140:.1:150)
@test pdf(numerical,139.)==0
@test pdf(numerical,151.)==0
m=MixtureModel(ContinuousUnivariateDistribution[truncated(Normal(145.4,.5),140,150),numerical],[.8,.2])
m2=replace_component(m,1,truncated(Normal(145.45,.55),140,150))
@test probs(m2)==probs(m)
@test component(m2,2)===component(m,2)
@test quadgk(x->pdf(m2,x),140,150)[1]≈1
w=continuous_sweights(m2)
@test_throws ArgumentError continuous_sweights(MixtureModel([Normal(),Normal(1,1)],[.5,.5]),(-1.,1.))
ext=ExtendedMixtureModel(components(m2),[800.,200.])
@test continuous_sweights(MixtureModel(ext))(145.)≈w(145.)
println("Interoperability checks passed")
include("patches/ChebyshevSupportPatch.jl")
@test pdf(b,139.)==0
@test pdf(b,151.)==0
@test logpdf(b,139.) == -Inf
@test cdf(b,139.)==0
@test cdf(b,151.)==1
@test pdf(bounded,139.)==0
@test pdf(bounded,151.)==0
@test all(isapprox(pdf(numerical,x),pdf(b,x);rtol=1e-10) for x in 140:.1:150)
println("Local support patch: outside-support and in-range regression checks passed")
