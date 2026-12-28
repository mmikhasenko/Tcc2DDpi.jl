# Run with julia --project=. scripts/S-417-ope-matching.jl
# See S-417-ope-matching.md for the matching prescription and output fields.
include("S-416-triangle-singularity.jl")
using QuadGK: quadgk

# Keep only the diagonal D*⁰ contribution to the second threshold.
neutral(d::πDD, off) = πDD(d.ms, off, d.R13)
neutral(d::γDD, off) = γDD(d.ms, off, d.R13, d.μ12, d.μ13)

# In the parent rest frame x and y are the two spectator momenta in magnitude.
# Contract the two transverse D* decay currents at the exchanged pion pole.
function pion_exchange(d, s)
    p = pole_position(d.R12)
    a, b, _ = d.ms^2
    x = sqrt(λ(s, p, b))/(2sqrt(s))
    y = sqrt(λ(s, conj(p), b))/(2sqrt(s))
    ω = (real(p)-b)/sqrt(s)
    z = (ω^2-a-x^2-y^2)/(2x*y)
    α = (p+b-a)/(2p)
    spin = α*x^2 + conj(α)*y^2 + (1+abs2(α))*x*y*z
    # Coefficient of log[(q²(+1)-a)/(q²(-1)-a)] in the angular average.
    angular = -PS.f²/12 * spin/(4x*y)
    L = -8im*x*y * abs2(PS.pole_residue(d.R12)) * angular/(s*(8π)^2)
    (; z, angular, L)
end

# Reconstruct the two even functions from the endpoint on the adjacent sheet.
function endpoint_parts(d, k)
    (; s, offset, w) = triangle_endpoints(d, k)
    F0 = triangle_endpoints(d, 0).offset
    L = log_coefficient(d, s)
    A = -im*L*log((offset^2-(k*w)^2)/F0^2)
    (; A, B=triangle_B(d, k))
end

# Use a common normalization and scattering length for every additive component.
function ranges(samples, q, p)
    A = project(q, getproperty.(samples, :A), 1)
    B = project(q, getproperty.(samples, :B), 1)
    scale = 2fm_times_mev / (1000k₀)^2 / p.N
    constant = scale * 1000A
    normalization = -scale * p.ere[1] * B
    (; constant, normalization, even=constant+normalization)
end

# The crossed cut is the coherent density minus the two identical diagonal terms.
function crossed(grid, single, k, M, δm)
    u = evenparts(Amplitude((grid,)), δm, k, M)
    v = evenparts(Amplitude((single,)), δm, k, M)
    (; A=u.A-2v.A, B=u.B-2v.B)
end

# Compare the singular term with the complete cut in the same subtraction scheme.
function ope_study()
    (; model, δm) = nominal_inputs()
    grid = first(model.ik)
    d = grid.channel
    M = charged_pole_mass(model)
    @assert d.ms == (m1=mπ⁺, m2=mD⁰, m3=mD⁰) && d.R12 == d.R13 && d.R12 isa BW
    s = e2m(triangle_energy(M))^2
    ope = pion_exchange(d, s)
    @show ope log_coefficient(d, s)
    @assert isapprox(ope.z, 1; atol=1e-9)
    @assert isapprox(ope.L, log_coefficient(d, s); rtol=1e-9)
    p = expansion(model, δm, contour.radius, contour.n, M)
    q = nodes(contour.radius, contour.n)
    k = k₀ .* q
    # Split the nominal slope by final state, preserving the total B(0).
    channels = map(model.ik) do c
        ranges([evenparts(Amplitude((c,)), δm, t, M) for t in k], q, p)
    end
    nominal_fm = (; charged_pion=channels[1], neutral_pion=channels[2], photon=channels[3])
    total = scattering_parameters(p)
    @assert isapprox(sum(c.even for c in channels), total.r_even_fm; atol=1e-6)
    @assert isapprox(sum(c.constant for c in channels), total.r_constant_fm; atol=1e-6)
    @show nominal_fm
    # The neutral square root is analytic in charged k² on this circle.
    off = ZeroBW(m=d.R12.m, Γ=d.R12.Γ)
    cusps = map(Base.tail(model.ik)) do c
        n = neutral(c.channel, off)
        values = [im*discontinuity(n, e2m(energy(t, M)), :R13) for t in k]
        2fm_times_mev * 1000project(q, values, 1) / ((1000k₀)^2 * p.N)
    end
    neutral_cusp_fm = (; neutral_pion=cusps[1], photon=cusps[2])
    @show neutral_cusp_fm
    endpoint = ranges(endpoint_parts.(Ref(d), k), q, p)
    kt = k3b(triangle_energy(M), M)
    near = map(k) do t
        L = log_coefficient(d, e2m(energy(t, M))^2)
        (; A=-im*L*log(1-(t/kt)^2), B=-L*log((1-t/kt)/(1+t/kt))/t)
    end
    nearest = ranges(near, q, p)
    @show nearest endpoint
    single = πDD(d.ms, d.R12, off)
    rows = map((3e-6, 1.5e-6)) do step
        c = interpolated(d, grid.cutoff; mstep=step)
        v = interpolated(single, grid.cutoff; mstep=step)
        interference = ranges([crossed(c, v, t, M, δm) for t in k], q, p)
        # Derivative of the once-subtracted dispersion tail at the complex threshold.
        sb = (M+mD⁰)^2
        tail = quadgk(x -> (ρ_thr(c, sqrt(x))-2ρ_thr(v, sqrt(x)))/(x-sb)^2,
            grid.cutoff^2, Inf; rtol=1e-8)[1]
        tail_fm = -2fm_times_mev/1000 * sb/(M*mD⁰) * tail/(π*p.N)
        @show step interference tail_fm
        (; step_keV=1e6step, interference_fm=interference, tail_fm)
    end
    @assert abs(rows[1].interference_fm.even-rows[2].interference_fm.even) < 0.001
    residual_fm = total.r_even_fm - endpoint.even - sum(cusps)
    @show residual_fm
    (; ope, nominal_fm, nearest_fm=nearest, endpoint_fm=endpoint, rows,
        neutral_cusp_fm, residual_fm)
end

if abspath(PROGRAM_FILE) == @__FILE__
    writejson(joinpath(nominal, "ope-matching.json"), ope_study())
end
