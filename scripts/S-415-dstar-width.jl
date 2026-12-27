# Run with julia --project=. scripts/S-415-dstar-width.jl
include("S-413-nominal-ere.jl")
using X2DDpi: fI_II, fII_I, subthreshold, secant
using xDDPhaseSpace: pole_residue

# Retain the nominal masses, couplings and total on-shell widths.
function running(d::πDD)
    pion(r, mπ) = PWaveBW(m=r.m, Γ=r.Γ, ma=mD⁰, mb=mπ)
    plus = pion(d.R12, mπ⁺)
    other = d.ms.m1 == mπ⁺ ? plus : pion(d.R13, mπ⁰)
    πDD(d.ms, plus, other)
end

# Match the pole in σ, where the constant-width denominator vanishes at m²-i mΓ.
function matched_bw(r)
    z = pole_position(r)
    m = sqrt(real(z))
    BW(m=m, Γ=-imag(z)/m)
end

# Compare the lower rim with real cubature, then close the charged cut by its residue.
function rim_errors(c, branch)
    d = c.channel
    rim = maximum((-0.36, 0.0, 0.03)) do e
        abs(ρ_thr(d, e2m(e-1e-9im))/ρ_thr(d, e2m(e); rtol=1e-7) - 1)
    end
    m = branch - 2e-5im
    left, right = m-1e-12, m+1e-12
    jump = abs((ρ_thr(d, right)+discontinuity(d, right, :R12))/ρ_thr(d, left)-1)
    @assert max(rim, jump) < 1e-6
    (; rim, jump)
end

# Expand only channels that share a single charged D* pole.
function observables(model, δm)
    mass = sqrt(pole_position(first(model.ik).channel.R12))
    branch = mass + mD⁰
    @assert all(c -> abs(first(branch_points(c)) - branch) < 8eps(abs(branch)), model.ik)
    # Resolve shifts smaller than the nominal minimizer tolerance.
    Epole_MeV = secant(δm-0.02im, δm-0.03im; xtol=1e-9, ftol=1e-12) do e
        denominator_II(model, e, δm)
    end
    p = expansion(model, δm, contour.radius, contour.n, mass)
    (; Ebranch_MeV=m2e(branch), Epole_MeV, Γ_keV=-2000imag(Epole_MeV),
        scattering_parameters(p)...)
end

# Check the analytic charts at both endpoints and on each side of the Dπ cut.
function isobar(r)
    a, b = r.a, r.b
    @assert all(z -> fI_II(z, r) == fII_I(z, r), (a, b))
    x = (a+b)/2
    @assert fI_II(complex(x, 0.0), r) ≈ subthreshold(x, r) ≈ fII_I(complex(x, -0.0), r)
    @assert fI_II(r.m^2, r) ≈ conj(fII_I(r.m^2, r)) ≈ im/(r.m*r.Γ)
    (; threshold_GeV=sqrt(a), pseudothreshold_GeV=sqrt(b),
        pole_GeV=sqrt(pole_position(r)), residue=pole_residue(r))
end

if abspath(PROGRAM_FILE) == @__FILE__
    (; model, δm) = nominal_inputs()
    channels = map(c -> c.channel, model.ik)
    charged, neutral, photon = channels
    d = running(neutral)
    poles = (charged=isobar(d.R12), neutral=isobar(d.R13))
    running_photon = "--photon" in ARGS
    r12, r13 = running_photon ? (d.R12, d.R13) : (matched_bw(d.R12), matched_bw(d.R13))
    γ = γDD(photon.ms, r12, r13, photon.μ12, photon.μ13)
    @assert all(abs.(branch_points(γ) .- branch_points(d)) .< 8eps(e2m(0)))

    # Rebuild all three grids at the same spacing and channel cutoffs.
    rebuild(ds) = Amplitude(map((ch, c) -> interpolated(ch, c.cutoff; mstep=3e-6), ds, model.ik))
    fixed = rebuild(channels)
    variable = rebuild((running(charged), d, γ))
    branch = first(branch_points(first(variable.ik)))
    checks = map(c -> rim_errors(c, branch), variable.ik)
    constant = observables(fixed, δm)
    pwave = observables(variable, δm)
    shift = map(-, pwave, constant)

    # Compare total densities by direct cubature at the same real masses.
    real_axis = map((δm, 0.0, m2e(mD⁺ + mDˣ⁰))) do e
        m = e2m(e)
        ρ0 = sum(c -> ρ_thr(c.channel, m), fixed.ik)
        ρ1 = sum(c -> ρ_thr(c.channel, m), variable.ik)
        (; E_MeV=e, constant=ρ0, pwave=ρ1, relative_shift=ρ1/ρ0-1)
    end
    @show constant pwave shift real_axis
    filename = running_photon ? "dstar-width.json" : "dstar-width-ddpi.json"
    writejson(joinpath(nominal, filename),
        (; δm_MeV=δm, poles, constant, pwave, shift, real_axis, checks))
end
