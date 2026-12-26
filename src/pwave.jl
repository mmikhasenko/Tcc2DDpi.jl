import xDDPhaseSpace as PS

"""
    PWaveBW(; m, Γ, ma, mb)

Elastic P-wave Breit–Wigner with pole parameterization in the pair invariant
σ (GeV²). Supply the nominal mass, on-shell width and daughter masses in GeV.
The imaginary term scales as p(σ)³/√σ. Fields `a` and `b` are the squared
threshold and pseudothreshold. `pole_position` returns the lower pole in σ.
"""
struct PWaveBW
    m::Float64
    Γ::Float64
    a::Float64
    b::Float64

    function PWaveBW(; m, Γ, ma, mb)
        ma > 0 && mb > 0 && m > ma + mb && Γ > 0 ||
            throw(ArgumentError("expected positive masses and width with m > ma + mb"))
        new(m, Γ, (ma+mb)^2, (ma-mb)^2)
    end
end

# W = √σ Γ(σ) ∝ p³/√σ. Factor the two roots to connect the open rims.
function widthterm(z, r::PWaveBW)
    a, b, s = r.a, r.b, r.m^2
    p = sqrt(complex((z-a)/(s-a))) * sqrt(complex((z-b)/(s-b)))
    r.m*r.Γ * p^3 * (s/z)^2
end

# Continue the upper physical rim to the lower second sheet and vice versa.
fI_II(z, r::PWaveBW) = inv(r.m^2 - z - im*widthterm(z, r))
fII_I(z, r::PWaveBW) = inv(r.m^2 - z + im*widthterm(z, r))
PS.Jᴵᴵ(z, r::PWaveBW) = fI_II(z, r)
PS.Jᴵ(z, r::PWaveBW) = fII_I(z, r)
# Real Dalitz points below threshold use conjugate physical boundary values.
PS.Jᴵ(z::Real, r::PWaveBW) = conj(fI_II(z, r))
PS._has_cut(::PWaveBW) = true

# Differentiate the inverse propagator with respect to the pair invariant.
inverse_slope(z, r::PWaveBW) = -1 - im*widthterm(z, r)*(1.5/(z-r.a) + 1.5/(z-r.b) - 2/z)

# Follow the simple pole from its constant-width position.
function pole_position(r::PWaveBW)
    z = r.m^2 - im*r.m*r.Γ
    for _ in 1:12
        d = r.m^2 - z - im*widthterm(z, r)
        abs(d) < 8eps(abs(z)) && imag(z) < 0 && return z
        z -= d/inverse_slope(z, r)
    end
    error("P-wave pole did not converge")
end

# The residue of the lower pole includes the derivative of the width.
PS.pole_residue(r::PWaveBW) = inv(inverse_slope(pole_position(r), r))

# Between the two endpoints both physical boundary values coincide.
function subthreshold(z, r::PWaveBW)
    p = sqrt((r.a-z)/(r.m^2-r.a)) * sqrt((z-r.b)/(r.m^2-r.b))
    inv(r.m^2 - z - r.m*r.Γ*p^3*(r.m^2/z)^2)
end
