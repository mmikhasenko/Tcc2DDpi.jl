# Strength of the charged-pion triangle

Run `julia --project=. scripts/S-416-triangle-singularity.jl --plot` to regenerate
the [table](../results/nominal/triangle-singularity.json) and
[figure](../plots/triangle-singularity.png). The [script](S-416-triangle-singularity.jl)
uses the nominal model, signs and projection of [S-413](S-413-nominal-ere.md).
It leaves the denominator and its pole unchanged.

## Where the logarithm enters

Write $s=m^2$, $u=s_{12}$, $v=s_{13}$ for $\pi^+D^0D^0$ and let $p=M^2$
be the lower charged isobar pole. One interference term contains
$C(s,u,v)J^{\rm II}(u)J^{\rm I}(v)$, with $C$ the covariant spin factor.
The second term exchanges the two identical spectators. In the threshold
discontinuity the outer contour takes the residue at $u=p$. For the nominal
constant width the inner propagator has just the pole at $\bar p$. Split

$$
\frac{C(s,p,v)}{v-\bar p} =
\frac{C(s,p,\bar p)}{v-\bar p}
+\frac{C(s,p,v)-C(s,p,\bar p)}{v-\bar p}.
$$

The second term is regular there. The diagonal terms have no crossed pole.
With $r=\mathrm{Res}_{u=p}J^{\rm II}(u)$ and the pion coupling $f^2$ of
xDDPhaseSpace, both pairings together give

$$
\Delta\rho_\triangle =
L(s)\log\frac{v_+-\bar p}{v_--\bar p},\qquad
L(s)=2(2\pi i)\frac{1}{2\pi s(8\pi)^2}\frac{f^2}{12}
|r|^2 C(s,p,\bar p).
$$

For $a=m_\pi^2$, $b=m_D^2$ and signed $k=k_*$,

$$
v_\pm=a+b+\frac{(p+a-b)(s-p-b)}{2p}
\pm \frac{mk\sqrt{\lambda(p,a,b)}}{p}.
$$

Choose the log continuous from zero at $k=0$. Reversing $k$ exchanges
the endpoints, so $B_\triangle=-\Delta\rho_\triangle/k$ is even.
On the positive rim $v_+=\bar p$ at the near triangle. The coefficient
of the local logarithm is invariant under a change of log scale. For
the low orders we assign the **entire endpoint ratio** with its varying
prefactor to the triangle. Moving analytic terms into the remainder would
change this assignment.

## Sheet and strength checks

Approach $E_\triangle$ from below at $E_\triangle-i\epsilon$. The real
Dalitz integral with finite widths is smooth there. The sheet-II value
$D(k)$ approaches a finite limit. Its adjacent value
$D(-k)=D(k)-2i\Delta\rho$ carries the log. Thus the leading log
coefficients of $A$ and $B$ are $-iL_\triangle$ and
$-L_\triangle/k_\triangle$, respectively. Their leading divergences
cancel in $A/B$, which tends to $ik_\triangle$ with possible inverse-log
corrections. This does not imply analyticity of the ratio.

For $N=B(0)$ the three determinations of the normalized strength are

$$
\ell=-\frac{L(s_\triangle)}{k_\triangle N},\qquad
\frac{\Delta\rho_{\pi^+}(\epsilon/10)-\Delta\rho_{\pi^+}(\epsilon)}
{\log(10) k_\triangle N}\to\ell,\qquad
-j\beta_j\to\ell,
$$

where $B/N=\sum_j\beta_j(k/k_\triangle)^{2j}$. The last limit follows
from the series of $\log(1-k^2/k_\triangle^2)$ when this singularity
dominates. The varying prefactor produces finite-order corrections.
The table pairs each endpoint estimate with consecutive distances in
`epsilon_MeV`. The same decade difference divided by $-\log(10)$ for
the full denominator tests the absence of a sheet-II log.

## What contributes to the range difference?

![Endpoint approach, odd coefficients and relative contributions](../plots/triangle-singularity.png)

The dashed line is the magnitude from the double residue. The left panel
uses the smaller distance in each pair. The middle panel shows $|j\beta_j|$.
The right panel divides each magnitude by that of the corresponding full
coefficient. The complex contributions add before taking magnitudes.

Project $B_\triangle$ on the S-413 circle and subtract its coefficients
from those of the full three-channel $B$. The table lists coefficients
in ascending powers of $(k/k_0)^2$, starting at the constant. Repeat
the projection on the larger S-413 check circle with more nodes, subtracting
before projection. The absolute change in the remainder is recorded as
`variation`. Where the two curves meet, the remainder is numerically unresolved.

The triangle accounts for nearly all of the slope despite its small
contribution to the constant. The remainder falls rapidly relative to
the full coefficients before reaching the numerical resolution.
For each part $X$ use the **same** nominal $N$ and inverse length,

$$
S_X=\frac{B_X'(0)}{N},\qquad
\Delta r_X=-2\hbar c\,a_{\rm scatt}^{-1} S_X,\qquad
\sum_X\Delta r_X=r_{\rm even}-r_{\rm constant}.
$$

The derivative is with respect to $k^2$ in MeV squared. The inverse length
is in MeV. An analytic polynomial in energy cancels in $B$ but can change
the inverse length. These contributions describe the normalization
difference at fixed nominal parameters. They do not predict the shift of
either range after removing interference and refitting the pole.

[S-417](S-417-ope-matching.md) matches this logarithm to the angular
projection of one-pion exchange and derives its contribution to the even
range alongside the nearby $D^+D^{*0}$ threshold.
