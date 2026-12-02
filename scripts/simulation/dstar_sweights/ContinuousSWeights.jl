module ContinuousSWeights
using Distributions, QuadGK, LinearAlgebra
export continuous_sweights, ContinuousWeights, replace_component
struct ContinuousWeights{M}
    model::M
    information::Matrix{Float64}
    inverse::Matrix{Float64}
    interval::Tuple{Float64,Float64}
end
"""Expected-information sWeights for normalized components on a common finite interval.
Throws outside the fit range; application must explicitly mask those candidates.
Rejects singular/ill-conditioned information rather than silently using a pseudoinverse.
"""
function continuous_sweights(model::MixtureModel, interval=(minimum(model),maximum(model)); rtol=1e-10)
    a,b=Float64.(interval); a<b && isfinite(a+b) || throw(ArgumentError("finite ordered bounds required"))
    cs=components(model); n=length(cs)
    all(isapprox(quadgk(x->pdf(c,x),a,b;rtol)[1],1;atol=1e-7) for c in cs) || throw(ArgumentError("components must be normalized on interval"))
    information=[quadgk(x->begin f=pdf(model,x); f>0 ? pdf(cs[i],x)*pdf(cs[j],x)/f : 0. end,a,b;rtol)[1] for i=1:n,j=1:n]
    cond(information)<1e10 || throw(ArgumentError("components not distinguishable: ill-conditioned information"))
    inverse=Matrix(inv(cholesky(Symmetric(information))))
    ContinuousWeights(model,information,inverse,(a,b))
end
function (w::ContinuousWeights)(x::Real)
    w.interval[1]<=x<=w.interval[2] || throw(DomainError(x,"outside fit range"))
    f=pdf(w.model,x); f>0 || throw(DomainError(x,"zero mixture density"))
    w.inverse * [pdf(c,x) for c in components(w.model)] / f
end
replace_component(m::MixtureModel,i,c)=MixtureModel(ContinuousUnivariateDistribution[j==i ? c : component(m,j) for j=1:ncomponents(m)],copy(probs(m)))
end
