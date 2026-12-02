# Demonstration-only runtime patch; not loaded by the physics analysis.
# Mirrors the proposed upstream diff. No installed package files are modified.
Distributions.pdf(d::DistributionsHEP.StandardChebyshev,x::Real) =
    abs(x)>1 ? zero(float(x)) : d.polynomial(x)/d.integral
Distributions.logpdf(d::DistributionsHEP.StandardChebyshev,x::Real) = log(pdf(d,x))
Distributions.cdf(d::DistributionsHEP.StandardChebyshev,x::Real) =
    x<=-1 ? zero(float(x)) : x>=1 ? one(float(x)) : DistributionsHEP.integrate(d.polynomial,-1.0,x)/d.integral
