# Expansion at the complex D⁰D*⁺ threshold

Run `julia --project=. scripts/S-413-nominal-ere.jl` from the repository root. Add `--plot` to regenerate the figure.
It reads the three stored grids in [model.json](../results/nominal/model.json)
and the central subtraction point −0.3592 MeV in settings.json.
[ere-kstar.json](../results/nominal/ere-kstar.json) contains the coefficients and checks.

## One circle on two sheets

Let $M=\sqrt{m_{D^{*+}}^2-i m_{D^{*+}}\Gamma_{D^{*+}}}$ and $m_D=m_{D^0}$.
Use the local inverse of `k3b`,

$$
m(k)=\sqrt{M^2+k^2}+\sqrt{m_D^2+k^2},\qquad
k^2=\frac{\lambda(m^2,M^2,m_D^2)}{4m^2}.
$$

Here $k=k_*$ and $E=m-m_D-m_{D^{*+}}$ in consistent units.
At $k=0$, $E_b=(0.000000433-0.041700i)$ MeV.
A full circle $k(t)=R e^{2\pi i t}$, $0\le t\le1$, winds twice around
$m_b=M+m_D$ in the mass plane. The first winding exchanges $k$ and $-k$,
and the second closes the contour. The Taylor coefficients satisfy

$$
[k^n]D=\frac{1}{2\pi i}\oint_{|k|=R}\frac{D(k)}{k^{n+1}}\,dk.
$$

We pair points half a turn apart. For the sign $k_c$ returned
by `k3b(E)`, the two inverse amplitudes are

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

Both functions are locally even. Put $q=k/(10\,\mathrm{MeV})$ and
$q_l=0.8\exp[i\pi(l+1/2)/64]$ for $0\le l<64$.
For each even function $F$, the coefficient of $q^{2j}$ is estimated by
$\sum_l F(q_l)/q_l^{2j}$ divided by 64. Pairing opposite momenta halves
the number of denominator evaluations and avoids subtracting two large
denominators to recover the odd part.

## Two normalizations

With $N=B(0)=(0.01031950+0.00067171i)\,\mathrm{GeV}^{-1}$ the full
series $D/N=\sum_j c_j q^j$ contains higher odd powers.
With $D/B=K(k^2)-ik$, the function $K=A/B$ has only even powers.
In the package sign convention $K=a^{-1}+r k^2/2+\cdots$.

| Power of q | D/N (MeV) | K (MeV) |
|---:|---:|---:|
| 0 | −33.118702 + 2.101992i | −33.118702 + 2.101992i |
| 1 | −10i | 0 |
| 2 | −1.117625 + 0.114743i | −1.039466 + 0.293250i |
| 3 | 0.055175 − 0.020098i | 0 |
| 4 | −0.028236 + 0.009883i | −0.008916 + 0.037365i |
| 5 | 0.007015 − 0.004269i | 0 |
| 6 | −0.002939 + 0.002150i | 0.001259 + 0.005931i |
| 7 | 0.001027 − 0.000939i | 0 |

The complex reciprocal gives $a=(-5.93427-0.37664i)$ fm.
The quadratic coefficient of $D/N$ gives $r=(-4.41075+0.45284i)$ fm.
For $K$ it gives $r=(-4.10230+1.15732i)$ fm because the variation of
$B$ multiplies the nonzero constant term. Subtracting just $-ik$ from
$D/N$ leaves a cubic term, hence a branch cut in energy.

## Triangle and numerical limits

In the pion rest frame the two D energies at the interfering poles are
$u=(M^2-m_\pi^2-m_D^2)/(2m_\pi)$ and its conjugate. Parallel momenta give
the near Dalitz endpoint

$$
s_\triangle=2\operatorname{Re} M^2-m_\pi^2+
2(|u|^2-|u^2-m_D^2|).
$$

This gives $E_\triangle=0.213299$ MeV and
$k_c=20.4110+1.9764i$ MeV. The adjacent sheet has opposite momentum.
The logarithm in the discontinuity bounds the radius for the full series
by 20.5065 MeV. For $B=\sum b_j q^{2j}$, a logarithm predicts
$b_j\sim C/(j z^j)$ with $z=(k_c/10\,\mathrm{MeV})^2$.
The ratio estimate at $j=8$ gives $20.33+1.97i$ MeV.
Approaching $E_\triangle$ from below, the final two decade increments
of the charged-pion discontinuity are about $-1.77\times10^{-5}i$.

All extraction circles (7–8.5 MeV) stay below the real energy axis.
The stored dispersion density is piecewise linear. Its nearest nonzero
slope jump is at $E_j=0.000590$ MeV, or $|k_j|=8.98275$ MeV. Integrating
the term $\max(x-E_j,0)$ against the dispersion kernel generates
a term proportional to $(E-E_j)\log(E_j-E)$. This gives a tighter upper
bound for the full interpolated series. The common dispersion term cancels
in $B$, so its coefficient ratios can still probe the triangle. Small
finite-order errors outside the grid bound do not establish convergence.

Varying radius and node count (32–96) changes the reported
coefficients by less than 0.000004 MeV. This measures contour stability
at fixed grid, excluding interpolation uncertainty.

![Relative truncation error for real momentum on both sheets](../plots/nominal-ere.png)

The dashed line marks the modulus of a complex singularity. The real
momentum scan does not pass through it. The nominal pole lies outside
this circle, so the local series cannot justify extrapolating to the pole.

## Sensitivity to linear interpolation

Run `julia --project=. scripts/S-413-nominal-ere.jl --grid` to regenerate
the [grid study](../results/nominal/ere-grid.md). The script evaluates all
three channels on a 1.5 keV mesh and takes every second, fourth or eighth
sample for the coarser grids. The cutoff, subtraction point, 8 MeV contour
and 64 nodes stay fixed. The rebuilt 3 keV grid reproduces the stored
coefficients to the precision shown. The odd coefficients agree on all grids.

For each even coefficient the ratio
$|c(4h)-c(2h)|/|c(2h)-c(h)|$ ranges from 3.92 to 4.21 across the two
triplets, consistent with a leading quadratic error. Extrapolating the
finest pair to zero spacing shifts $a^{-1}$ and the constant-normalization
$r$ by 0.0011% and 0.028%, respectively, relative to the nominal model.
The shifts grow to 0.83% for $c_4$ and 4.9% for $c_6$. The nominal grid
therefore gives stable leading parameters, while precision work on the
sixth-order term warrants refinement. These shifts estimate the effect
of grid spacing at fixed order and do not bound the full Taylor remainder.
