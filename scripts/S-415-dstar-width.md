# P-wave D* widths in DDπ with pole matching in γDD

Run `julia --project=. scripts/S-415-dstar-width.jl`. The [study](S-415-dstar-width.jl)
writes [the observables for both models and their difference](../results/nominal/dstar-width-ddpi.json).
The [nominal calculation](S-413-nominal-ere.md) keeps its constant width.

Use the charged propagator directly in Julia with

```julia
using X2DDpi
r = PWaveBW(m=mDˣ⁺, Γ=ΓDˣ⁺, ma=mD⁰, mb=mπ⁺)
M = sqrt(pole_position(r))
```

## Pair invariant and sheets

Use one elastic Dπ channel per D* charge, D⁰π⁺ for D*⁺ and D⁰π⁰ for D*⁰,
with the nominal total width on shell. Both pion final states use the
same charged propagator. This approximation omits a separate D⁺π⁰ cut
and a radiative self-energy.

Let $z$ be the pair mass squared, $a=(m_D+m_\pi)^2$ the threshold and
$b=(m_D-m_\pi)^2$ the pseudothreshold. For BW mass $m$ and width $\Gamma_0$ use

$$
p(z)=\frac{\sqrt{z-a}\sqrt{z-b}}{2\sqrt z},\qquad
W(z)=\sqrt z\,\Gamma(z)=m\Gamma_0\frac{m}{\sqrt z}
\left(\frac{p(z)}{p(m^2)}\right)^3.
$$

[The propagator](../src/pwave.jl) takes each principal root separately.
In $W$ the powers of $\sqrt z$ combine to $z^{-2}$. The two roots leave
a cut on $[b,a]$ in each of the following analytic representations.

$$
f_{\mathrm{I,II}}(z)=\frac{1}{m^2-z-iW(z)},\qquad
f_{\mathrm{II,I}}(z)=\frac{1}{m^2-z+iW(z)}.
$$

The first index labels the upper half-plane and the second the lower.
Above threshold, follow the first function from sheet I into II across
the real axis. The other function gives the reverse continuation.
The physical discontinuity there is $2iW/[(m^2-z)^2+W^2]$.
For $b<x<a$ the physical values $f_{\mathrm{I,II}}(x+i0)$ and
$f_{\mathrm{II,I}}(x-i0)$ coincide. Both equal
$1/(m^2-x-|W(x+i0)|)$. This common value continues locally using
$\sqrt{a-z}$ and $\sqrt{z-b}$.

Find the lower pole $z_p$ from $m^2-z_p-iW(z_p)=0$. Its residue in $z$
is $[-1-iW'(z_p)]^{-1}$. The conjugate pole and residue belong to the
other function. In xDDPhaseSpace the labels `Jᴵᴵ` and `Jᴵ` refer to
the lower and upper poles respectively.

## Pole matching in γDD

The D* pole shifts when the Dπ width runs. Keeping the original constant
BW parameters in γDD would put a second charged branch point inside the
expansion circle. Instead, for each charge take the Dπ pole $z_p$ in the
**squared** pair mass and set

$$
m_\gamma=\sqrt{\operatorname{Re}z_p},\qquad
\Gamma_\gamma=-\frac{\operatorname{Im}z_p}{m_\gamma}.
$$

Then $m_\gamma^2-i m_\gamma\Gamma_\gamma=z_p$. This matches the pole
location only. The constant-width propagator retains its residue of $-1$
and has no Dπ cut. The photon couplings and the real reference threshold
are unchanged. Rebuild the γDD dispersion grid with the matched propagators.

The physical pion Dalitz regions lie above the chosen Dπ thresholds.
All three channels therefore use their existing xDDPhaseSpace contours.
The script checks that DDπ and γDD share both complex thresholds to
machine precision. For each channel it checks the real-axis limit against
direct cubature and compares the two rims of the downward charged cut
after adding the residue.

## Three-channel comparison

Both models include π⁺D⁰D⁰, π⁰D⁺D⁰ and γD⁺D⁰. Rebuild their linear
grids at the same spacing and channel cutoffs. Hold the subtraction point
and the real energy reference fixed. Solve $D_{\rm II}(E_p)=0$ by
[complex secant iteration](../src/math.jl) and report
$\Gamma=-2\operatorname{Im} E_p$. For each model use its own charged
$M=\sqrt{z_p}$ in both directions of the
[momentum map and expansion](S-413-nominal-ere.md). All three charged
discontinuities contribute to the same change of sheet.

In the [output](../results/nominal/dstar-width-ddpi.json), `constant`
uses nominal widths throughout and `pwave` uses the matched model.
`shift` gives the latter minus the former for the complex threshold,
pole, width, scattering length and both effective-range conventions.
`real_axis` compares the total density by direct cubature at the
subtraction point and both real DD* thresholds. The `checks` array
follows the channel order in [model.json](../results/nominal/model.json).

## Extending the running width to γDD

Run `julia --project=. scripts/S-415-dstar-width.jl --photon` to use the
same P-wave propagators in all three channels. In this [separate output](../results/nominal/dstar-width.json),
`pwave` includes the Dπ cuts in γDD. The two runs share the same poles and
nominal reference. Compare their `pwave` entries to isolate the effect of
using the full propagator in γDD. No radiative self-energy is added.

In [γDD](../src/mainmodel-gamma.jl) the physical interval straddles the
Dπ threshold. For each ordering split the outer mass at its threshold
and at both projections of the inner threshold onto the Dalitz boundary.
Between the projections integrate the inner interval in two pieces,
using the common subthreshold value and then the open-channel function.
Track the logarithm of the upper pole on the open piece. Outside the
projections only the subthreshold piece remains. At the charged pole
the residue cycle uses that same subthreshold continuation. The contour
is local to the pole search and the expansion circle.
