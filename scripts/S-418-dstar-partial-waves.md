# How much D wave does the covariant vertex generate?

[Julia calculation](S-418-dstar-partial-waves.jl) · [Generated fractions](../results/nominal/dstar-partial-waves.json)

Keep one pairing in $T_{cc}^+ \to D^{*+}D^0 \to \pi^+ D^0 D^0$ by setting
the second propagator in the nominal `πDD` channel to `ZeroBW`. This isolates
the boost effect at the production vertex. The calculation excludes exchange
interference and dynamical S–D mixing from rescattering.

## From the tensor to helicities

Let $P$ be the parent momentum, $Q=p_\pi+p_D$ the selected pair momentum,
$s=P^2$ and $\sigma=Q^2$. Write $m_D=m_{D^0}$ and $m_\pi=m_{\pi^+}$.
The pair momentum in the parent frame and the pion momentum in the pair frame are

$$
k=\frac{\sqrt{\lambda(s,\sigma,m_D^2)}}{2\sqrt{s}},\qquad
q=\frac{\sqrt{\lambda(\sigma,m_\pi^2,m_D^2)}}{2\sqrt{\sigma}},
\qquad \lambda(x,y,z)=(x-y-z)^2-4yz.
$$

The transverse current $j=p_\pi-Q(p_\pi\cdot Q)/\sigma$ is $(0,\mathbf q)$
in the pair frame. Choose the axis along the boost to the parent frame and
let $z=\cos\theta_\pi$ be the pion direction cosine in the pair frame.
Only the longitudinal spatial component acquires the factor

$$
\gamma=\frac{s+\sigma-m_D^2}{2\sqrt{s\sigma}}=\sqrt{1+k^2/\sigma}.
$$

The parent polarization sum gives the diagonal tensor
$-j^2+(P\cdot j)^2/s=q^2[1+(\gamma^2-1)z^2]$.
Removing the common $qJ(\sigma)$ and choosing zero azimuth, the amplitudes are
$M_h=H_h d^1_{h0}(\theta_\pi)$ with $(H_{-1},H_0,H_{+1})=(1,\gamma,1)$.

## LS projection

For $L=0,2$ use the orthonormal basis

$$
Y^L_h=\sqrt{2L+1}\,\langle L0,1h\mid 1h\rangle d^1_{h0}(\theta_\pi),
\qquad A_L=\frac12\int_{-1}^1 dz\sum_{h=-1}^{1}Y^{L*}_h M_h.
$$

The transverse products are proportional to $1-z^2$ and the longitudinal
product to $z^2$. Two Gauss–Legendre points integrate both exactly.
`gauss(2)` supplies weights for the integral over $[-1,1]$, so the script
divides them by two for the angular average.

Each squared Wigner function averages to $1/3$. In the same helicity order
the Clebsch–Gordan weights including $\sqrt{2L+1}$ are $(1,1,1)$ and
$(1,-2,1)/\sqrt{2}$. Hence

$$
A_S=\frac{2+\gamma}{3},\qquad A_D=-\frac{\sqrt{2}}{3}(\gamma-1).
$$

At fixed $\sigma$ the D-wave intensity fraction is

$$
f_D=\frac{2(\gamma-1)^2}{3(2+\gamma^2)}
=\frac{k^4}{18\sigma^2}+\mathcal O(k^6/\sigma^3).
$$

The boost changes the amplitude at order $k^2/\sigma$. Squaring it suppresses
the D-wave fraction by four powers of the small ratio $k/\sqrt{\sigma}$.

## Fractions at fixed total energy

Angular integration removes S–D interference. With the nominal Breit–Wigner
$J(\sigma)$, the three-body phase space and the pion P wave give

$$
I_L(s)=\int_{(m_D+m_\pi)^2}^{(\sqrt{s}-m_D)^2}
d\sigma\,\frac{kq^3}{\sqrt{\sigma}}\,|J(\sigma)A_L|^2,
\qquad F_L=\frac{I_L}{I_S+I_D}.
$$

At the nominal two-body threshold the finite width still allows
$\sqrt{\sigma}<m_{D^{*+}}$ and hence nonzero $k$.

Run `julia --project=. scripts/S-418-dstar-partial-waves.jl` from the repository root.
The script checks the numerical projections against the formulas and the coherent
angular distribution against the single-pair tensor. The JSON records
`S_fraction` and `D_fraction` as unit fractions for each `s_GeV2` and
`E_MeV`, where $E=\sqrt{s}-m_{D^{*+}}-m_D$.
