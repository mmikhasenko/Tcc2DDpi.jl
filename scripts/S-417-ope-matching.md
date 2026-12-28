# What part of the effective range comes from pion exchange?

Run `julia --project=. scripts/S-417-ope-matching.jl` for the
[table](../results/nominal/ope-matching.json). The [calculation](S-417-ope-matching.jl)
projects the nominal denominator with the conventions of [S-413](S-413-nominal-ere.md).
It reads the [nominal model](../results/nominal/model.json) and
[subtraction point](../settings.json) through the [S-413 script](S-413-nominal-ere.jl).
It keeps the pole and the amplitude fixed throughout. The generated JSON
is the single source of numerical results for this decomposition.

## Reading the result

The nearby $D^+D^{*0}$ threshold accounts for most of the negative real
part of the nominal even range. The charged-pion triangle accounts for
most of its imaginary part. The decomposition is

$$
r_{\rm even}=r_{D^+D^{*0}}+r_{\triangle}+r_{\rm rem}.
$$

| Term | How to obtain it from the JSON |
|---|---|
| Full even range | Sum the `even` fields in `nominal_fm` over the three final states |
| Neutral-isobar cusp | Sum both entries in `neutral_cusp_fm` |
| Charged-pion triangle | Use `endpoint_fm.even` |
| Remainder | Use `residual_fm` |

Add the **complex values** before taking magnitudes. The final-state
sum and the mechanism decomposition describe the same range. For example,
the neutral-isobar cusp contributes to both the photon and neutral-pion
final states.

The remaining fields document the checks. In `ope`, `z`, `angular` and
`L` correspond to $z_\pi$, $H$ and $L$ below. Compare `endpoint_fm`
with `nearest_fm` and each `rows[].interference_fm`. Each row gives the
grid spacing in `step_keV`. Its `tail_fm` is already included in the
interference range. Complex values use `re` and `im`.

## The cut of a single exchange

Consider the parent self-energy with pion exchange between two resonant
$DD^*$ pairs. Cut the two spectator lines and the pion. In the parent
rest frame call the spectator momenta $\boldsymbol x,\boldsymbol y$,
their magnitudes $x,y$ and their angle cosine $z$. Set $a=m_\pi^2$,
$b=m_D^2$, $u=(P-p_x)^2$, $v=(P-p_y)^2$, $P^2=s$. The exchanged momentum
is $q=P-p_x-p_y$. The cut replaces the pion propagator by its
positive-energy mass-shell delta function. Integrating out the pion
three-momentum and the overall orientation gives

$$
d\Phi_3=\frac{x^2 y^2\,dx\,dy\,dz}{32\pi^3 E_x E_y E_\pi}
\delta(\sqrt{s}-E_x-E_y-E_\pi)
=\frac{du\,dv}{128\pi^3s}.
$$

Here $|\partial_z E_\pi|=xy/E_\pi$ and $|du/dx|=2\sqrt s\,x/E_x$.
The uncut isobars on opposite sides give $J^{\rm II}(u)J^{\rm I}(v)$
and the reversed ordering. Thus the cut gives exactly the crossed
density with the source and symmetry conventions of [S-416](S-416-triangle-singularity.md).
The diagonal density instead has both propagators in the same invariant.

## Angular projection and residue

At $u=p=M^2$, $v=\bar p$ put

$$
x=\frac{\sqrt{\lambda(s,p,b)}}{2\sqrt s},\quad
y=\frac{\sqrt{\lambda(s,\bar p,b)}}{2\sqrt s},\quad
q^0=\frac{\mathrm{Re}\,p-b}{\sqrt s},\quad
z_\pi=\frac{(q^0)^2-a-x^2-y^2}{2xy}.
$$

The near endpoint is $z_\pi=1$. At equal real isobar masses it gives
$s=2(p+b)-a$. Its position relative to threshold changes sign at
$m_\pi=M-m_D$, as in the [on-shell exchange projection, Fig. 1](https://arxiv.org/pdf/2407.04649).
The conjugate-pole prescription here follows from the cut.

Project the two decay currents transverse to the isobar momenta. Their
spatial parts in the source frame are $\boldsymbol y+\alpha\boldsymbol x$
and $\boldsymbol x+\bar\alpha\boldsymbol y$, with
$\alpha=(p+b-a)/(2p)$ at the pion pole. Their scalar product is

$$
C_\pi=\alpha x^2+\bar\alpha y^2+(1+|\alpha|^2)xy z_\pi.
$$

Write $Q(z)=q^2-a+i0=2xy(z_\pi-z)+i0$. Splitting
$C(z)=C_\pi+[C(z)-C_\pi]$ leaves a regular integral and a log,

$$
\frac12\int_{-1}^1 dz\,\frac{f^2}{12}\frac{C(z)}{Q(z)}
=H\log\frac{Q(+1)}{Q(-1)}+\text{regular},\qquad
H=-\frac{f^2}{12}\frac{C_\pi}{4xy}.
$$

The sign follows from $dQ/dz=-2xy$. Substituting the numerator into
the residue of the crossed density gives

$$
L=2(2\pi i)\frac{|r|^2}{128\pi^3s}\frac{f^2}{12}C_\pi
=-\frac{8i xy |r|^2}{s(8\pi)^2}H,
$$

where $r$ is the isobar residue. The script compares this with the covariant
Dalitz numerator at the endpoint. This matches the singular part of one
exchange in the source projection. It does not fix off-shell terms, the
normalization of an elastic scattering potential, or its iterations.

## A local prescription for the even part

The [S-416 script](S-416-triangle-singularity.jl) supplies the Dalitz
endpoints and the logarithmic coefficient. The discontinuity fixes the
odd part. To assign an even part, let
$F(k)=v_-(k)-\bar p$, so $F(-k)=v_+(k)-\bar p$. Put the log on the
adjacent sheet and subtract at threshold,

$$
D_\pi(k)=-2iL(s)\log[F(k)/F(0)].
$$

Then $D_\pi(k)-D_\pi(-k)=2i\Delta\rho_\triangle$ exactly.
The even part is $-iL\log[F(k)F(-k)/F(0)^2]$. An analytic function of
$k^2$ can still be added. Compare this assignment with retaining the
near zero alone, $F(k)/F(0)\mapsto 1+k/k_\triangle$, and with the full
charged interference computed from the coherent grid minus twice the
single-pair grid. Each grid uses the nominal matching mass and the
same real subtraction. Repeat at half spacing. The table also isolates
the contribution from the extrapolated density above the matching mass
by differentiating the dispersion kernel, $1/(s'-s_b)^2$, with
$ds/dk^2=s_b/(M m_D)$ at $s_b=(M+m_D)^2$.

## Why the contributions add

Write $D=A(k^2)-ikB(k^2)$ and $K=A/B$. The quotient rule gives

$$
\frac{r_{\rm even}}{2\hbar c}=K'(0)
=\frac{A'(0)}{B(0)}-\frac{A(0)B'(0)}{B(0)^2}.
$$

For each component use the same $N=B(0)$ and $K(0)=A(0)/N$ in

$$
r_X=\frac{2\hbar c}{N}\left[A_X'(0)-K(0)B_X'(0)\right].
$$

Use consistent units and differentiate in charged $k^2$. The terms
are labelled `constant` and `normalization`, and their sum `even`.
Normalizing each channel by its own slope would spoil additivity.

## Why the second threshold gives a negative range

For orientation take stable particles and measure $E$ from the lower
threshold. Let $\delta>0$ be the gap, $\mu_c,\mu_n$ the reduced masses,
$k^2=2\mu_c E$ and $\kappa_n=\sqrt{2\mu_n\delta}$. Below the upper
threshold the physical branch gives

$$
-ik_n=\sqrt{\kappa_n^2-(\mu_n/\mu_c)k^2}
=\kappa_n-\frac{\mu_n}{2\mu_c\kappa_n}k^2+O(k^4).
$$

If the two terms in the denominator are $-ig_c^2 k-ig_n^2 k_n$,
the upper channel contributes

$$
r_n=-\hbar c\,\frac{g_n^2}{g_c^2}\frac{\mu_n}{\mu_c\kappa_n}.
$$

The inverse momentum scale is kinematic. The coupling ratio determines
how strongly it enters. The script uses the finite-width discontinuity
instead of assuming equal couplings. For the $D^+D^{*0}$
threshold retain only the diagonal neutral isobar in the neutral-pion
and photon channels, in that order. Its part odd in the **neutral**
momentum is half the sheet difference $i\Delta\rho_{13}$. It is even in
the charged momentum here, so only $A_X'$ contributes.

The residual subtracts the charged endpoint prescription and both neutral
cusps from the nominal even range. The full interference and near-zero
rows are alternative assignments, never additional contributions.
The remainder includes regular propagation, other interference and
subtraction choices. Its smallness in this model alone cannot identify
a short-distance interaction or establish compositeness.
