
# masses
const mπ⁰ = 0.1349768
const mπ⁺ = 0.13957039
const mD⁰ = 1.86483
const mD⁺ = 1.86965
# 
const mDˣ⁺ = 1.86483 + 145.4258e-3 # m(D) + Δm(D*,D) from PDG
const mDˣ⁰ = 2.00685
# 
const ΓDˣ⁺ = 83.4e-6
const ΓDˣ⁰ = 55.2e-6
const mγ = 0.0
# 

const thr_D⁰Dˣ⁺ = mD⁰ + mDˣ⁺

e2m(e) = (mD⁰ + mDˣ⁺) + e * 1e-3
m2e(m) = (m - mD⁰ - mDˣ⁺) * 1e3

"""Complex D*⁺ pole mass in GeV for the nominal constant-width Breit–Wigner."""
const Dx_pole_const_width = sqrt(mDˣ⁺^2 - im * mDˣ⁺ * ΓDˣ⁺)

# NR quantities
const μDˣ⁺D⁰ = mDˣ⁺ * mD⁰ / (mDˣ⁺ + mD⁰)
const Eᵦˣ⁺ = m2e(Dx_pole_const_width + mD⁰)

# Δllh = Δ² / 2σ²
const ΔNLL_90CL = 1.352 # 90% → Δ=1.644σ; 
const ΔNLL_95CL = 1.921 # 95% → Δ=1.959σ
const ΔNLL_68CL = 0.5   # 68% → Δ=1σ

# units conversion
const fm_times_mev = 197.3269804
# 
function tophysicsunits(p::NamedTuple)
    @unpack a⁻¹, r = p
    a_fm = 1e-3 * fm_times_mev / real(p.a⁻¹)
    r_fm = 1e-3 * fm_times_mev * p.r
    (; a_fm, r_fm)
end


"""
    k3b(e, M)

Relativistic Dˣ⁺D⁰ momentum in GeV for a complex D* pole mass `M` in GeV.
Pass `Dx_pole_const_width` for the nominal model or `sqrt(pole_position(r))`
for a running-width propagator `r`. The energy offset `e` is in MeV.
"""
function k3b(e, M)
    m = e2m(e)
    p = cis(π / 4) * sqrt((m - (M + mD⁰)) * cis(-π / 2)) *
        sqrt(m + (M + mD⁰)) * sqrt(m - (M - mD⁰)) * sqrt(m + (M - mD⁰)) / (2 * m)  # branch cut down
    return p
end

"""
    kNR(e)

Non-relativistic expression for Dˣ⁺D⁰ break-up momentum
"""
function kNR(e)
    μ = μDˣ⁺D⁰
    Eᵦ = Eᵦˣ⁺
    # 
    p = cis(π / 4) * sqrt(2μ * (e - Eᵦ) / 1e3 * cis(-π / 2)) # branch cut down
    return p
end
