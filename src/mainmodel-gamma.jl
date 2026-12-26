# coupling constants
const μ₀ = -3.77
const μ₊ = 1.0

γDD(ms, R12, R13) = γDD(ms, R12, R13, μ₊, μ₀)

const PWavePhoton = γDD{T,PWaveBW,PWaveBW} where T

# The lower γD boundary stays below the inner Dπ threshold locally.
# Only the upper boundary crosses it, twice as the outer mass increases.
Base.@noinline function photon_integral(t, s, q, upper, split, phase, rtol)
    a, b = PS._bounds(t, s, q)
    u, c = q^2, complex(t.inner.a)
    kernel(v, f) = PS._kernel(t, s, u, v, upper, f)
    low = PS._checked_integral(a, split ? c : b, rtol) do v
        kernel(v, subthreshold(v, t.inner))
    end
    split || return low
    residue = PS._kernel(t, s, u, t.upper, 0, t.residue)
    high = PS._integrate_pole(c, b, t.upper, residue, phase; rtol, branch_point=c) do v
        kernel(v, fII_I(v, t.inner))
    end
    low + high
end

# Split at the outer threshold and the two projections of the inner threshold.
Base.@noinline function photon_density(t, m, rtol)
    s = m^2
    l, h = PS._projected(merge(t, (; upper=t.inner.a)), m)
    start, turn, stop = PS._hook_points(merge(t, (; upper=nothing)), m)
    c = sqrt(t.outer.a)
    real(start) < real(l) < c < real(h) < real(turn) ||
        throw(DomainError(m, "outside the local γDD contour"))
    middle = [l, complex(c), h]
    PS._avoid_endpoints!(middle, t, m)
    points = [start; middle; turn; stop]
    total, phase = zero(s), 0.0
    for (a, b) in zip(points, Iterators.drop(points, 1))
        a == b && continue
        split = real(l) <= real(a) < real(h)
        q(x) = a + x*(b-a)
        if split
            bounds(x) = (t.inner.a, last(PS._bounds(t, s, q(x))))
            θ = PS._track_phase(bounds, t.upper; initial_phase=phase)
            phase = θ(1.0)
        else
            abs(phase) < π || error("open γD segment failed to close")
            θ = x -> 0.0
        end
        total += PS._checked_integral(0.0, 1.0, rtol) do x
            z = q(x)
            r = t.outer
            lo, hi = real(a) < c ? (subthreshold(z^2, r), subthreshold(z^2, r)) :
                (fI_II(z^2, r), fII_I(z^2, r))
            # Compile the inner quadrature separately from the outer adaptive rule.
            inner = Base.inferencebarrier(photon_integral)(t, s, z, hi, split, θ(x), rtol/5)::ComplexF64
            2z*(b-a)*lo*inner
        end
    end
    PS._phase_space_factor(s)*total
end

# Only the pole and k* circle share this local ordering of the γDD endpoints.
function check_photon_window(m)
    -0.65 < real(m2e(m)) < 0.1 && -0.1 < 1000imag(m) <= 0 ||
        throw(DomainError(m, "outside the γDD study window"))
end

"""
    ρ_thr(d::PWavePhoton, m::Complex; rtol=2e-7)

Continue the γDD density with two Dπ P-wave propagators near D*⁺D⁰.
The local contour covers the Tcc pole and the threshold expansion circle.
Real masses use the ordinary Dalitz cubature.
"""
function PS.ρ_thr(d::PWavePhoton, m::Complex; rtol=2e-7)
    isreal(m) && return complex(ρ_thr(d, real(m); rtol))
    check_photon_window(m)
    sum(t -> photon_density(PS._topology(t), m, rtol), PS._pairs(d))
end

"""
    discontinuity(d::PWavePhoton, m, :R12; rtol=2e-7)

Charged D* residue cycle in the local γDD contour. At the charged pole the
entire inner interval continues from below the Dπ threshold.
"""
function PS.discontinuity(d::PWavePhoton, m::Number, pair::Symbol; rtol=2e-7)
    pair === :R12 || throw(ArgumentError("only the charged D* cycle is used"))
    check_photon_window(m)
    t = PS._topology(first(PS._pairs(d)))
    q = sqrt(t.p)
    z = m-t.threshold
    iszero(z) && return zero(complex(m))
    sign = real(z) < 0 && imag(z) < 0 ? -1 : 1
    sign*2π*im*PS._phase_space_factor(m^2)*PS.pole_residue(t.outer) *
        photon_integral(t, m^2, q, fII_I(t.p, t.outer), false, 0.0, rtol)
end
