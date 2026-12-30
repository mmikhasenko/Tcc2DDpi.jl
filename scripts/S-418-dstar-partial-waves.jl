# Run with julia --project=. scripts/S-418-dstar-partial-waves.jl
# See S-418-dstar-partial-waves.md for the projection and output conventions.
include("S-413-nominal-ere.jl")
using QuadGK: gauss, quadgk
using ThreeBodyDecays: clebschgordan, wignerd
import xDDPhaseSpace as PS

# LS basis with the quantization axis along the Dπ pair momentum.
# The inner product sums parent helicities and averages over z = cos θπ.
basis(L, h, z) = sqrt(2L+1)*clebschgordan(L, 0, 1, h, 1, h)*wignerd(1, h, 0, z)

# The integrand is quadratic in z, so two Gauss–Legendre points suffice.
const angular_rule = zip(gauss(2)...)

# In units of q J(σ), the boosted pion current has components
# (sin θ/√2, γ cos θ, -sin θ/√2).
function project_ls(L, γ)
    sum(angular_rule) do (z, weight)
        transverse = sqrt((1-z^2)/2)
        (weight/2) * (transverse*(basis(L,-1,z)-basis(L,1,z)) + γ*z*basis(L,0,z))
    end
end

# Integrate the two orthogonal intensities over the physical Dπ invariant mass.
function fractions(d, e)
    a, b, c = d.ms
    m = e2m(e)
    s = m^2
    lo, hi = (a+b)^2, (m-c)^2
    function density(σ, L)
        w = sqrt(σ)
        q² = (σ-lo)*(σ-(a-b)^2)/(4σ)
        k² = (hi-σ)*((m+c)^2-σ)/(4s)
        γ = sqrt(1+k²/σ)
        weight = sqrt(k²*q²)/w
        amp = project_ls(L, γ)
        @assert isapprox(amp, L == 0 ? (γ+2)/3 : -sqrt(2)*(γ-1)/3; atol=2e-15)
        (weight/2) * q² * abs2(Jᴵᴵ(σ, d.R12)*amp)
    end
    bounds = unique([lo, clamp(d.R12.m^2, lo, hi), hi])
    S, D = map((0, 2)) do L
        first(quadgk(σ -> density(σ, L), bounds...; rtol=1e-9))
    end

    # Check the coherent angular distribution against the single-pair tensor.
    σ = (lo+hi)/2
    q² = λ(σ,a^2,b^2)/(4σ)
    k² = λ(s,σ,c^2)/(4s)
    γ = sqrt(1+k²/σ)
    for z in (-0.9, 0.0, 0.5, 1.0)
        t = a^2+c^2+(σ+a^2-b^2)*(s-σ-c^2)/(2σ) + 2m*sqrt(k²*q²/σ)*z
        tensor = real(PS.decay_matrix_element_squared(d, s, σ, t))
        spin = sum(abs2(sum(project_ls(L,γ)*basis(L,h,z) for L in (0,2))) for h in -1:1)
        @assert isapprox(PS.f²/12*q²*abs2(Jᴵᴵ(σ,d.R12))*spin, tensor; rtol=1e-11)
    end
    (; E_MeV=e, s_GeV2=s, S_fraction=S/(S+D), D_fraction=D/(S+D))
end

if abspath(PROGRAM_FILE) == @__FILE__
    (; model, δm) = nominal_inputs()
    d = first(model.ik).channel
    @assert d.ms == (m1=mπ⁺, m2=mD⁰, m3=mD⁰)
    single = πDD(d.ms, d.R12, ZeroBW(m=d.R12.m, Γ=d.R12.Γ))
    rows = fractions.(Ref(single), [δm, 0, 0.2, 1, 5, 10, 20])
    foreach(println, rows)
    writejson(joinpath(nominal, "dstar-partial-waves.json"), rows)
end
