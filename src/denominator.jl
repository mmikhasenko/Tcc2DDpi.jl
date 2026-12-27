struct Amplitude{T, F}
    ik::T
    corrections::F
end

Amplitude(ik) = Amplitude(ik, zero)

# Select the charged isobar in each channel convention.
charged_isobar(c::DˣD) = c.R
charged_isobar(c::Union{πDD,γDD}) = c.R12

"""
    charged_pole_mass(model::Amplitude)
    charged_pole_mass(channel::Union{πDD,γDD,DˣD})

Complex D*⁺ pole mass in GeV for the D*⁺D⁰ expansion. The Tcc channels
place D*⁺ in R12 (R for the single-isobar model). Require a common
threshold before using a single momentum for the sum.
"""
function charged_pole_mass(c::Union{πDD,γDD,DˣD})
    z = pole_position(charged_isobar(c))
    !isnothing(z) && c.ms.m3 == mD⁰ ||
        throw(ArgumentError("expected an active D*⁺ with a D⁰ spectator"))
    sqrt(z)
end

charged_pole_mass(model::Amplitude{<:interpolated}) = charged_pole_mass(model.ik.channel)

function charged_pole_mass(model::Amplitude{<:Tuple})
    poles = map(grid -> charged_pole_mass(grid.channel), model.ik)
    M = first(poles)
    all(p -> abs(p - M) < 8eps(abs(M)), poles) ||
        throw(ArgumentError("the channels must share a D*⁺D⁰ branch point"))
    M
end

"""
    denominator_I(a::Amplitude, e, δm)

First-sheet inverse amplitude. `e` and the subtraction point `δm` are MeV
relative to the D⁰D*⁺ reference threshold. The correction receives `e` in
MeV; phase-space and dispersion calls receive absolute masses in GeV.
"""
function denominator_I(a::Amplitude{<:interpolated}, e, δm)
    m = e2m(e)
    m0 = e2m(δm)
    -(dispersive(a.ik, m) - real(dispersive(a.ik, m0))) + a.corrections(e)
end

"""
    denominator_II(a::Amplitude, e, δm)

Continue the inverse amplitude to sheet II below the real axis. Both
energy arguments retain the same MeV convention as `denominator_I`.
"""
function denominator_II(a::Amplitude{<:interpolated}, e, δm)
    imag(e) ≥ 0 ?
    denominator_I(a, e, δm) :
    denominator_I(a, e, δm) - 2im * ρ_thr(a.ik, e2m(e))
end

# sum of several channels
denominator_I(a::Amplitude{T}, e, δm) where {T <: Tuple{Vararg{interpolated}}} =
    sum(-(dispersive(ik, e2m(e)) - real(dispersive(ik, e2m(δm)))) for ik in a.ik) +
    a.corrections(e)
denominator_II(a::Amplitude{T}, e, δm) where {T <: Tuple{Vararg{interpolated}}} =
    imag(e) ≥ 0 ?
    denominator_I(a, e, δm) :
    denominator_I(a, e, δm) - 2im * sum(ρ_thr(ik, e2m(e)) for ik in a.ik)

"""
    pole_position(a::Amplitude, δm; init = [δm, 0.1 * δm])

Find a sheet-II pole of a multichannel amplitude by minimizing
`abs2(1000 * denominator_II(a, e, δm))` from the real and imaginary
coordinates in `init`. The returned `invD` is the minimum objective.
Both `δm` and `e = m_pole + im * half_Γ_pole` are offsets in MeV from
the real D⁰D*⁺ threshold. The physical width is `-2 * half_Γ_pole`.
"""
function pole_position(a::Amplitude{T}, δm; init = [δm, 0.1 * δm]) where {T <: Tuple{Vararg{interpolated}}}
    abs2D(x) = abs2(1000 * denominator_II(a, complex(x...), δm))
    fitres = optimize(abs2D, init)
    return NamedTuple{(:m_pole, :half_Γ_pole, :invD)}(
        [fitres.minimizer..., fitres.minimum])
end


struct NonRelBW
end
function denominator_I(d::NonRelBW, e, δm)
    ik(e) = 1im * sqrt(λ(e2m(e)^2, mDˣ⁺^2, mD⁰^2)) / (2 * e2m(e))
    ike = ik(e)
    ik0 = ik(δm + 1e-6im)
    return -ike + real(ik0)
end
