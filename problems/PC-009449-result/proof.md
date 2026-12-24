# A passive dilation obstruction and an active mechanical one-way exceptional bound state

Linear autonomous wave systems with positive stored energy, including passive nonreciprocal and delayed realizations. A separate classical construction uses an externally powered controlled force.

Uniform boundedness on the full energy space excludes every real-frequency finite-energy Jordan chain. A compressed resolvent estimate also excludes a genuine higher-order pole seen at bounded ports. Outside this class two antisymmetric mechanical side modes on a propagating chain can realize a compact dark Jordan block with a real eigenfrequency and square-root splitting, using an active displacement-to-force transducer.

## A no-go statement including passive memory

Use the positive energy Hilbert space after quotienting zero-energy gauges. Assume the autonomous linear dynamics $`T(t)`$ is a strongly continuous uniformly bounded semigroup on this space. This includes a passive energy inequality for zero incident fields, irrespective of reciprocity. Auxiliary propagating lines, material oscillator coordinates and fields storing a delay must be included if needed to obtain this evolution. For a generator chain $`(A+i\omega)v=0`$, $`(A+i\omega)w=v\ne0`$ with real $`\omega`$, uniqueness gives

```math
T(t)w=e^{-i\omega t}(w+tv).
```

This contradicts the bound, even when the frequency is embedded in continuous spectrum. A longer chain includes such a pair. The same conclusion holds for a power-bounded period map on the unit circle by taking integer powers.

Even if a reduced model's putative generalized vector cannot be lifted into the energy space, for bounded injection $`B`$ and observation $`C`$ the Laplace integral gives

```math
\|C(s-A)^{-1}B\|\le\|C\|\|B\|\sup_t\|T(t)\|/\operatorname{Re}s.
```

A pole of order two or higher with nonzero leading coefficient on approach from the physical right half-plane is impossible. This covers analytic finite-dimensional reductions that equal such compressed resolvents. It imposes no pole interpretation on a threshold branch point, an unobservable determinant zero or a pole only on another sheet. Passivity here concerns total energy, including any mediator of a one-way coupling.

## A powered realization with no intrinsic damping

Take an infinite chain of unit masses joined by unit springs. Its squared-frequency band is $`[0,4]`$. At site zero attach four unit masses, in two pairs $`A,B`$. Each side mass is connected to site zero by a spring $`k=1/2`$ and to ground by another $`1/2`$. Use orthonormal differences $`q_i=(x_{i+}-x_{i-})/\sqrt2`$ and corresponding sums $`s_i`$. At zero control these are two degenerate compact difference modes at frequency one, embedded in the chain band. The chain feels only sums. The sum sector can contain additional dark combinations, so split them away by adding a spring energy $`c_i(x_{i+}+x_{i-})^2/4`$ on each pair with $`c_A=1,c_B=2`$ (a grounded lever reading the sum). This changes no difference equation.

Use an ideal nonloading differential displacement sensor on $`B`$ and an externally powered proportional force source on $`A`$, applying opposite forces $`\pm g q_B/\sqrt2`$ to its two masses. The equal opposite forces need no traveling mediator. In a lumped circuit analog the source is an ideal voltage-controlled current source with capacitor voltages encoding displacements. The mechanical specification uses an instantaneous local servo, with no auxiliary signal line or dissipative element in the equations. A reverse servo of gain $`p`$ is the test perturbation. The exact isolated equations are

```math
\ddot q_A+q_A=gq_B,\qquad \ddot q_B+q_B=pq_A.
```

For $`g\ne0,p=0`$ the positive-frequency root is one of algebraic multiplicity two in this sector with one eigenvector. Indeed driving from $`q_B=\cos t`$ produces $`(g/2)t\sin t`$ in $`A`$. Both the eigenvector and the generalized motion have identically zero sum coordinates and chain displacement, so radiate into neither direction. There is no additional localized eigenvector at one in the remaining sector. An in-band square-summable chain solution must vanish on both tails by the constant-coefficient recurrence, then also at the origin, forcing both detuned sums to vanish.

With $`p`$ turned on, the positive roots are $`\sqrt{1\pm\sqrt{gp}}`$. The one-way operating point is also reached by coalescence of two compact simple modes as $`p\downarrow0`$ for positive $`g`$. No absorption sets an eigenmode lifetime. The instantaneous power fed to the mechanics is $`g q_B\dot q_A`$ at the exceptional point. It can sustain secular growth, so this system escapes precisely the bounded-energy hypothesis. A passive isolator with a hidden terminated port would not realize these equations without accounting for its extra channel.

## Context and sources

The question and loss mechanism come from 2309.01501. The reflector example 2510.23086 describes a chiral quasi-BIC, and 2609.13086 describes nonuniform intrinsic loss. I address exactly real poles with all energy channels included and give a different powered wave realization. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9449) · [arXiv 2309.01501](https://arxiv.org/abs/2309.01501) · [arXiv 2510.23086](https://arxiv.org/abs/2510.23086) · [arXiv 2609.13086](https://arxiv.org/abs/2609.13086)
