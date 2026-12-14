# Four-momenta are (px, py, pz, E) in GeV. Three-momenta are Cartesian.

const V3 = SVector{3, Float64}
const V4 = SVector{4, Float64}

# Five final-state tracks: K− π+ from the first D0, K− π+ from the second, bachelor π+.
const MD = mD⁰
const MPI = mπ⁺
const MK = 0.493677
const MASSES = (MK, MPI, MK, MPI, MPI)
const CHARGES = (-1.0, 1.0, -1.0, 1.0, 1.0)
const NAMES = ("k1", "pi1", "k2", "pi2", "bach")

p3(v) = V3(v[1], v[2], v[3])

# A negative m² from roundoff is clipped to zero.
mass(v) = sqrt(max(0.0, v[4]^2 - sum(abs2, p3(v))))
pt(v) = hypot(v[1], v[2])

# The pT floor keeps η finite for a track along the beam.
eta(v) = asinh(v[3] / max(pt(v), 1e-15))

p4(p, m) = V4(p..., sqrt(sum(abs2, p) + m * m))

# Lorentz boost of v by a velocity b with |b| < 1. A vanishing velocity is unchanged.
function boost(v, b)
    b2 = sum(abs2, b)
    b2 < 1e-30 && return v
    γ = 1 / sqrt(1 - b2)
    bp = dot(b, p3(v))
    V4((p3(v) + ((γ - 1) * bp / b2 + γ * v[4]) * b)..., γ * (v[4] + bp))
end

# Boost a rest-frame four-vector into the lab of `parent`.
# M is the rest mass used for the boost, so the parent need not be exactly on shell.
function boostto(v, parent, M)
    b = p3(parent) / parent[4]
    γ = parent[4] / M
    bp = dot(b, p3(v))
    V4((p3(v) + (γ * γ / (γ + 1) * bp + γ * v[4]) * b)..., γ * (v[4] + bp))
end

# Isotropic unit vector: cosθ uniform on [-1, 1], azimuth uniform on [0, 2π).
function direction(rng)
    z = 2 * rand(rng) - 1
    ϕ = 2π * rand(rng)
    r = sqrt(1 - z * z)
    V3(r * cos(ϕ), r * sin(ϕ), z)
end

# Two-body decay. The breakup is sampled in the parent rest frame and boosted to the lab.
function twobody(rng, parent, m1, m2)
    M = mass(parent)
    k = sqrt(max(0.0, (M^2 - (m1 + m2)^2) * (M^2 - (m1 - m2)^2))) / (2 * M)
    p = k * direction(rng)
    boostto(p4(p, m1), parent, M), boostto(p4(-p, m2), parent, M)
end

# Limits of the other Dπ invariant at fixed s, for a DDπ system of mass M.
function bounds(s, M; pion_mass = MPI)
    mπ = pion_mass
    a = mπ^2 + MD^2 + (s + mπ^2 - MD^2) * (M^2 - s - MD^2) / (2 * s)
    h = sqrt(max(0.0, X2DDpi.λ(s, mπ^2, MD^2) * X2DDpi.λ(M^2, s, MD^2))) / (2 * s)
    a - h, a + h
end

# Proposal density in one invariant: 20% flat on [lo, hi], 80% Breit–Wigner at the D*.
# The Breit–Wigner is normalized by the difference of arctangents.
function spdf(s, lo, hi; resonance_mass = mDˣ⁺, resonance_width = ΓDˣ⁺)
    c = resonance_mass^2
    w = resonance_mass * resonance_width
    norm = atan((hi - c) / w) - atan((lo - c) / w)
    0.2 / (hi - lo) + 0.8 * w / ((s - c)^2 + w * w) / norm
end

# Importance-sample the DDπ Dalitz plot and return rest-frame four-vectors.
# s = m²(D1 π), t = m²(D2 π). The weight converts the proposal to |M|² / phase space.
function dalitz(rng, M, ch, rho; pion_mass = MPI, resonance_mass = mDˣ⁺, resonance_width = ΓDˣ⁺)
    mπ = pion_mass
    lo = (mπ + MD)^2
    hi = (M - MD)^2
    c = resonance_mass^2
    w = resonance_mass * resonance_width
    # One invariant from the mixture; the other is uniform inside the boundary.
    # The two Dπ axes are swapped half the time.
    s = rand(rng) < 0.2 ? lo + rand(rng) * (hi - lo) :
        c + w * tan(atan((lo - c) / w) + rand(rng) * (atan((hi - c) / w) - atan((lo - c) / w)))
    l, h = bounds(s, M; pion_mass)
    t = l + rand(rng) * (h - l)
    if rand(rng) < 0.5
        s, t = t, s
    end
    l1, h1 = bounds(s, M; pion_mass)
    l2, h2 = bounds(t, M; pion_mass)
    q = 0.5 * (
        spdf(s, lo, hi; resonance_mass, resonance_width) / (h1 - l1) +
        spdf(t, lo, hi; resonance_mass, resonance_width) / (h2 - l2)
    )
    me = real(X2DDpi.decay_matrix_element_squared(ch, M * M, s, t))
    @assert me >= -1e-8
    # rho = ∫ |M|² ds dt / (128 π³ M²), the same convention as xDDPhaseSpace.
    # q is the density of the symmetrized (s, t) proposal.
    weight = max(me, 0.0) / (q * rho * 128 * π^3 * M * M)
    # Reconstruct in the parent rest frame, then rotate the decay plane isotropically.
    E2 = (M * M + MD * MD - t) / (2 * M)
    E3 = (M * M + MD * MD - s) / (2 * M)
    k2 = sqrt(max(0.0, E2 * E2 - MD * MD))
    k3 = sqrt(max(0.0, E3 * E3 - MD * MD))
    s23 = M * M + mπ * mπ + 2 * MD * MD - s - t
    z = clamp((E2 * E3 - (s23 - 2 * MD * MD) / 2) / (k2 * k3), -1.0, 1.0)
    n = direction(rng)
    axis = abs(n[3]) < 0.9 ? V3(0, 0, 1) : V3(1, 0, 0)
    a = normalize(cross(n, axis))
    b = cross(n, a)
    ϕ = 2π * rand(rng)
    p2 = k2 * n
    p3v = k3 * (z * n + sqrt(1 - z * z) * (cos(ϕ) * a + sin(ϕ) * b))
    D1 = p4(p2, MD)
    D2 = p4(p3v, MD)
    pion = p4(-p2 - p3v, mπ)
    D1, D2, pion, weight, s, t
end

# Sample the parent. pT follows
#   f(pT) ∝ pT / [1 + (pT/p0)^2]^n    on  0 < pT < pt_max,
# rapidity is uniform on [y_min, y_max], and azimuth is uniform.
# The returned density is normalized on that support, for reweighting.
function production(rng, M, c)
    p0 = c["p0"]
    n = c["n"]
    pt_max = get(c, "pt_max", 40.0)
    y_min = c["y_min"]
    y_max = c["y_max"]
    # Cumulative probability of the untruncated spectrum up to the cutoff.
    normpt = 1 - (1 + (pt_max / p0)^2)^(1 - n)
    pT = p0 * sqrt((1 - rand(rng) * normpt)^(-1 / (n - 1)) - 1)
    y = y_min + rand(rng) * (y_max - y_min)
    ϕ = 2π * rand(rng)
    mt = hypot(M, pT)
    parent = V4(pT * cos(ϕ), pT * sin(ϕ), mt * sinh(y), mt * cosh(y))
    pdf = 2 * (n - 1) * pT / p0^2 * (1 + (pT / p0)^2)^(-n) /
          (y_max - y_min) / (2π) / normpt
    parent, pT, y, ϕ, pdf
end
