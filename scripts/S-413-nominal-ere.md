# Nominal Tcc⁺ pole and expansion at the complex D⁰D*⁺ threshold

Run `julia --project=. scripts/S-413-nominal-ere.jl` from the repository root. Add `--plot` to regenerate the figure.
It reads the three stored grids in [model.json](../results/nominal/model.json)
and the central subtraction point in [settings.json](../settings.json).
[S-413](S-413-nominal-ere.jl) writes the [central results](../results/nominal/ere-kstar.json),
coefficients and checks together. The subtraction point $\delta m$ is the
central value of `fitresults.δm0`. It fixes the real subtraction in the
inverse amplitude and is distinct from the pole position.

## Direct pole search

For the nominal three-channel amplitude without additional corrections,
write $m(E)=m_D+m_{D^{*+}}+E$ in consistent units. With $\Sigma_c$ the
dispersive integral for channel $c$, below the real axis we use

$$
D_{\rm II}(E)=\sum_c\left[
\operatorname{Re}\Sigma_c(m(\delta m))-\Sigma_c(m(E))-2i\rho_c(m(E))
\right].
$$

[`pole_position`](../src/denominator.jl) minimizes $|1000D_{\rm II}(E)|^2$
over the real and imaginary parts of $E$. The script checks the residual
and requires a lower-half-plane solution. It stores
$E_p=m_{\rm pole}-i\Gamma/2$ in `Epole_MeV`, relative to the **real**
D⁰D*⁺ threshold. The pole lies beyond the triangle radius in $k$, so
we search the full amplitude directly.

[S-007](S-007-polesearch.jl) propagates the uncertainty in $\delta m$ by
interpolating the [pole scan](../results/nominal/pole_default.json). Its signed
field `Γ_pole` equals $2\operatorname{Im} E_p$.

## One circle on two sheets

Let $M=\sqrt{m_{D^{*+}}^2-i m_{D^{*+}}\Gamma_{D^{*+}}}$ and $m_D=m_{D^0}$.
Read `M = charged_pole_mass(model)` from the D*⁺ lineshape and check that all
channels share the same threshold. For the nominal model this equals
`Dx_pole_const_width`. The local inverse of `k3b(E, M)` is

$$
m(k)=\sqrt{M^2+k^2}+\sqrt{m_D^2+k^2},\qquad
k^2=\frac{\lambda(m^2,M^2,m_D^2)}{4m^2}.
$$

Here $k=k_*$ and $E=m-m_D-m_{D^{*+}}$ in consistent units.
At $k=0$, $E_b=M-m_{D^{*+}}$.
A full circle $k(t)=R e^{2\pi i t}$, $0\le t\le1$, winds twice around
$m_b=M+m_D$ in the mass plane. The first winding exchanges $k$ and $-k$,
and the second closes the contour. The Taylor coefficients satisfy

$$
[k^n]D=\frac{1}{2\pi i}\oint_{|k|=R}\frac{D(k)}{k^{n+1}}\,dk.
$$

We pair points half a turn apart. For the sign $k_c$ returned
by `k3b(E, M)`, the two inverse amplitudes are

$$
D(k_c)=D_{\rm II},\qquad D(-k_c)=D_{\rm II}-2i\Delta\rho.
$$

$\Delta\rho$ sums only the discontinuities at this threshold. The charged-pion
channel contributes both coincident pairs and each other channel contributes R12.
Thus

$$
D(k)=A(k^2)-ikB(k^2),\qquad
A=D_{\rm II}-i\Delta\rho,\qquad B=-\Delta\rho/k_c .
$$

Both functions are locally even. Put $q=k/k_0$ and use the midpoint rule
on a half-circle, with the other half supplied by the paired sheet.

$$
q_l=\frac{R}{k_0}\exp\left[\frac{i\pi(l+1/2)}{L}\right],\qquad
[q^{2j}]F\simeq\frac1L\sum_{l=0}^{L-1}\frac{F(q_l)}{q_l^{2j}}.
$$

Apply this projection to $A$, $B$ and $A/B$. The JSON records the momentum
scale, radius and node count. Keep the mass contour below the real axis.

## Two normalizations

For $N=B(0)$ the series $D/N=\sum_j c_j q^j$ can contain higher odd powers.
Dividing by $B(k^2)$ instead gives $D/B=K(k^2)-ik$, where $K=A/B$ is even.
In the package sign convention,

$$
a^{-1}=c_0=K(0),\qquad
r_{\rm constant}=2c_2/k_0^2,\qquad
r_{\rm even}=2K'(0).
$$

The derivative is with respect to $k^2$. Both normalizations give the same
constant term. The quadratic terms differ because $B$ varies with $k^2$,
so $r_{\rm even}=r_{\rm constant}-2a^{-1}B'(0)/B(0)$ in natural units.

In the JSON, `D_over_N_MeV` and `A_over_B_MeV` contain coefficients in
ascending powers of $q$ and $q^2$, respectively. Calling the latter
coefficients $d_j$ and using `k_scale_MeV` for $k_0$, the lengths in fm are

$$
a=\frac{\hbar c}{d_0},\qquad
r_{\rm constant}=\frac{2\hbar c}{k_0^2}c_2,\qquad
r_{\rm even}=\frac{2\hbar c}{k_0^2}d_1.
$$

These are `a_fm`, `r_constant_fm` and `r_even_fm`. Quote the normalization
when reporting a range. [S-002](S-002-effectiverange.jl) uses matching at
the real threshold and reports range limits from width constraints.

## Triangle and convergence checks

In the pion rest frame the two D energies at the interfering poles are
$u=(M^2-m_\pi^2-m_D^2)/(2m_\pi)$ and its conjugate. Parallel momenta give
the near Dalitz endpoint

$$
s_\triangle=2\operatorname{Re} M^2-m_\pi^2+
2(|u|^2-|u^2-m_D^2|).
$$

Evaluate $k_\triangle$ at $m=\sqrt{s_\triangle}$. Its modulus bounds the
convergence radius. For $B=\sum b_j q^{2j}$ a logarithmic singularity
predicts $b_j\sim C/(j z^j)$ with $z=(k_\triangle/k_0)^2$. Compare the
kinematic location with

$$
k_0\sqrt{\frac{(j-1)b_{j-1}}{j b_j}}.
$$

Check for constant increments of the charged-pion discontinuity as the
distance to the endpoint decreases by decades from below the real axis.
[S-416](S-416-triangle-singularity.md) derives the logarithmic coefficient
and separates the triangle contribution to the difference between the two ranges.
Vary contour radius and node count at fixed grid and compare truncated
series with direct evaluations on both sheets. The dashed line in the
[error plot](../plots/nominal-ere.png) marks the triangle modulus.

## Linear interpolation

Linear interpolation formally adds terms proportional to
$(E-E_j)\log(E_j-E)$ at grid knots $E_j$. They cancel in $B$. The grid
check finds a negligible effect on the nominal inverse scattering length
and effective range. Higher orders are more sensitive.

Run [S-414](S-414-check-ere-grid.jl) with
`julia --project=. scripts/S-414-check-ere-grid.jl` to regenerate
[ere-grid.json](../results/nominal/ere-grid.json). Subsample a common fine
grid at fixed cutoff and contour. For each even coefficient, compare the
successive differences and extrapolate the finest pair assuming quadratic
interpolation error,

$$
\frac{|c(4h)-c(2h)|}{|c(2h)-c(h)|}\to4,\qquad
\hat c(0)=\frac{4c(h)-c(2h)}{3}.
$$

Rows follow the listed spacings and columns follow the listed powers.
The relative shift is $|\hat c(0)/c_{\rm stored}-1|$.
The expansion retains the stored nominal grid without applying this correction.

## Related calculations

The following studies answer different questions from the local expansion.
Run each script from the repository root with `julia --project=.` followed by its path.

- [S-002](S-002-effectiverange.jl) matches the real-threshold inverse amplitude
  and converts width limits into range bounds. [S-003](S-003-plotinverseamplitude.jl)
  plots the comparison with the nonrelativistic approximation.
- [S-007](S-007-polesearch.jl) scans the subtraction point over the configured
  grid and repeats the search for each statistical and systematic width limit.
  [S-009](S-009-plotcomplexplane.jl) shows these trajectories and the branch
  points in the same energy coordinates.
- [S-400](S-400-effectiverangecauchy.jl) compares the full model with models
  that successively omit the neutral resonance, retain only the charged-pion
  channel, retain a single pion pairing, and simplify the spin factor.
  It keeps a finite-radius energy contour and varies the subtraction
  point by its quoted uncertainty. [S-401](S-401-plotcompositeness.jl) uses
  this table for compositeness. [S-405](S-405-validate-effrange-expansion.jl)
  compares the approximations with the corresponding amplitudes.
- [S-407](S-407-fit-intervals.jl) fits real-energy samples of the charged-pion
  and full models. For each window it solves the complex least-squares problem

$$
\min_{\beta}\sum_j |D(E_j)-X_j\beta|^2,\qquad
X_j=(1,-ik_j,k_j^2/2),\qquad
\beta=(N/a,N,Nr)^T.
$$

Here $k_j$ is in GeV. In the [fit results](../results/nominal/ere-interval-fits.json),
`minimum` divides the squared residual by $\sum_j |D(E_j)|^2$.
The fitted parameters describe the selected interval. Both S-400 and S-407
use the convention $\hbar c/\operatorname{Re}(a^{-1})$ for
`a_fm`. Use the complex inverse length in GeV to recover the complex length.
