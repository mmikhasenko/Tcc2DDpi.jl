# Run with julia --project=. scripts/S-415-dstar-width.jl
include("S-413-nominal-ere.jl")
using X2DDpi: fI_II, fII_I, subthreshold, secant
using xDDPhaseSpace: pole_residue

# Retain the nominal masses, couplings and total on-shell widths.
function running(d::Union{πDD,γDD})
    pion(r, mπ) = PWaveBW(m=r.m, Γ=r.Γ, ma=mD⁰, mb=mπ)
    plus = pion(d.R12, mπ⁺)
    other = d.ms.m1 == mπ⁺ ? plus : pion(d.R13, mπ⁰)
    d isa γDD ? γDD(d.ms, plus, other, d.μ12, d.μ13) : πDD(d.ms, plus, other)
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

# Resolve shifts smaller than the nominal minimizer tolerance.
function pole_observables(model, δm)
    Epole_MeV = secant(δm-0.02im, δm-0.03im; xtol=1e-9, ftol=1e-12) do e
        denominator_II(model, e, δm)
    end
    (; Epole_MeV, Γ_keV=-2000imag(Epole_MeV))
end

# Expand only channels that share a single charged D* pole.
function observables(model, δm)
    mass = sqrt(pole_position(first(model.ik).channel.R12))
    branch = mass + mD⁰
    @assert all(c -> first(branch_points(c)) ≈ branch, model.ik)
    p = expansion(model, δm, contour.radius, contour.n, mass)
    (; Ebranch_MeV=m2e(branch), pole_observables(model, δm)..., scattering_parameters(p)...)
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
    charged, neutral, photon = model.ik
    include_photon = "--photon" in ARGS
    channels = include_photon ? model.ik : (charged, neutral)
    # Match the spacing and cutoff for each pair of grids.
    rebuild(f) = Amplitude(map(c -> interpolated(f(c.channel), c.cutoff; mstep=3e-6), channels))
    fixed, variable = rebuild(identity), rebuild(running)
    branch = first(branch_points(first(variable.ik)))
    d = last(variable.ik).channel
    poles = (charged=isobar(d.R12), neutral=isobar(d.R13))
    checks = map(c -> rim_errors(c, branch), variable.ik)
    constant = observables(fixed, δm)
    pwave = observables(variable, δm)
    shift = map(-, pwave, constant)
    if include_photon
        @show constant pwave shift
        writejson(joinpath(nominal, "dstar-width.json"),
            (; δm_MeV=δm, poles, constant, pwave, shift, checks))
    else
        # The unchanged photon channel has a different branch point in the mixed model.
        with_photon = map((constant=fixed, pwave=variable)) do pion
            pole_observables(Amplitude((pion.ik..., photon)), δm)
        end
        full_shift = map(-, with_photon.pwave, with_photon.constant)
        ddpi = (; constant, pwave, shift)
        full_pole = (; with_photon..., shift=full_shift)
        # Compare the real-axis densities at the subtraction point and both DD* thresholds.
        real_axis = map((δm, 0.0, m2e(mD⁺ + mDˣ⁰))) do e
            m = e2m(e)
            γ = ρ_thr(photon.channel, m)
            ρ0 = γ + sum(c -> ρ_thr(c.channel, m), fixed.ik)
            ρ1 = γ + sum(c -> ρ_thr(c.channel, m), variable.ik)
            (; E_MeV=e, constant=ρ0, pwave=ρ1, relative_shift=ρ1/ρ0-1)
        end
        @show ddpi full_pole real_axis
        writejson(joinpath(nominal, "dstar-width-ddpi.json"), (; δm_MeV=δm, poles, ddpi, full_pole, real_axis, checks))
    end
end
