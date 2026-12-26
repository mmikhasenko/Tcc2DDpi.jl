# A Dπ P-wave width for the D*

Run `julia --project=. scripts/S-415-dstar-width.jl`. The [study](S-415-dstar-width.jl)
writes [the observables for both models and their difference](../results/nominal/dstar-width.json).
The [nominal calculation](S-413-nominal-ere.md) keeps its constant width.

Use the charged propagator directly in Julia with

```julia
using X2DDpi
r = PWaveBW(m=mDˣ⁺, Γ=ΓDˣ⁺, ma=mD⁰, mb=mπ⁺)
M = sqrt(pole_position(r))
```

## Pair invariant and sheets

For each D* charge use one elastic channel, D⁰π⁺ or D⁰π⁰, in every final
state. Use the nominal total width on shell. This approximation omits
a separate D⁺π⁰ cut and a radiative self-energy. The γDD final state
still contributes to the Tcc amplitude.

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

## Three-body continuation

The pion Dalitz regions lie above the chosen pair thresholds.
For [γDD](../src/mainmodel-gamma.jl) the physical interval straddles the Dπ threshold. In each
ordering split the outer pair mass at its Dπ threshold and at both
projections of the inner Dπ threshold onto the Dalitz boundary.
Between the projections integrate the inner interval in two pieces
using the common subthreshold value and then the open-channel function.
Track the logarithm of the upper pole on the open piece. Outside those
projections only the subthreshold piece remains. At the charged pole
the residue cycle uses that same subthreshold continuation. This contour
is local to the pole search and the expansion circle.

The script checks the real-axis limit against independent cubature and
compares the two sides of the downward charged cut after adding the
residue. The `checks` array follows the channel order in
[model.json](../results/nominal/model.json).

## Comparison

Rebuild both linear grids at the same spacing and cutoff. Hold the
subtraction point and the real energy reference fixed. Solve
$D_{\rm II}(E_p)=0$ by [complex secant iteration](../src/math.jl) near the nominal pole
and report $\Gamma=-2\operatorname{Im} E_p$. For each model use its own
$M=\sqrt{z_p}$ in both directions of the [momentum map and expansion](S-413-nominal-ere.md).
The `shift` fields give P-wave minus constant for the complex threshold,
pole, width, scattering length and both effective-range conventions.
