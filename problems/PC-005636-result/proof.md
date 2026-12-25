# Exact finite-data ambiguity of a magnetic linear term even at fixed phonon background and spin entropy

The inference question. Under a broad positive magnetic spectrum with any continuous positive interval, finite calorimetry cannot require a nonzero intercept, even with exact subtraction. I derive competing low-temperature laws and an explicit resolution bound.

A constant low-gap density produces a linear term. Replacing it below a cutoff by a nodal density changes every measured $`C/T`$ above ten times the cutoff by at most 0.00127 percent of that linear coefficient. I show how to cancel even this difference at any finite set of temperatures while preserving positivity and total spin entropy. The actual leading term is therefore not determined by such data without spectral restrictions.

## Hold the nuisance terms fixed

Use the full phonon spectrum with the soft optical branch included, not a fit linear in squared temperature. For sample $`a`$ write

```math
C_a=C_{{\rm ph},a}+C_{{\rm nuc},a}+C_{{\rm defects},a}+C_{\rm mag}.
```

The last two sample-specific subtractions should be constrained by field and concentration controls, without assigning the same excitation to both defects and bulk. Even granting all three subtractions exactly, an ambiguity remains. Thus it cannot be cured just by improving a Debye fit.

Measure gaps in kelvin. A positive magnetic two-level density $`g(E)`$ in modes per formula unit per kelvin gives the molar heat capacity

```math
C_{\rm mag}=R\int_0^\infty g(E)K(E/T)dE,\qquad K(x)=\frac{x^2e^{-x}}{(1+e^{-x})^2}.
```

This follows by differentiating the Fermi occupation. It also describes the thermodynamics of independent fermionic positive-energy modes with multiplicities absorbed into $`g`$. Total entropy released is $`R\log 2\int g`$. For $`g=g_0+g_1 E+o(E)`$ the leading terms are

```math
C_{\rm mag}=R[(\pi^2/6)g_0 T+(9\zeta(3)/2) g_1 T^2+o(T^2)].
```

Integrate by parts using $`K=-x^2[d/dx](1+e^x)^{-1}`$ to obtain the moments. A two-dimensional Dirac cone corresponds to the linear density. A mobile nodal contribution may be held fixed in both constructions while changing a localized magnetic contribution invisible to direct heat conduction. Inferring the latter through phonon scattering would additionally require its coupling matrix elements.

## A quantitative indistinguishability window

Compare a constant $`g_0`$ at $`0<E<\delta`$ to $`g_0 E/\delta`$ there, with all higher energies fixed for the moment. Since $`K(x)\le x^2/4`$, the absolute change of $`C/T`$ divided by the removed intercept $`\gamma=R\pi^2 g_0/6`$ obeys

```math
\frac{|\Delta(C/T)|}{\gamma}\le\frac{6}{\pi^2}\int_0^{\delta/T}(1-xT/\delta)\frac{x^2}{4}dx
=\frac{(\delta/T)^3}{8\pi^2}.
```

This gives the quoted tolerance and applies to the full measured window, without a temperature-grid assumption.

## An exact finite-grid obstruction

Let $`T_1,\ldots,T_m`$ be any distinct positive measured temperatures. Start with any nonnegative continuous fitted density bounded below on a closed positive-energy interval with nonempty interior. Replace the density arbitrarily near zero by either of the alternatives above, blending continuously over a further shrinking interval. In addition to the $`m`$ heat capacities impose fixed total entropy. Their joint change tends to zero because the changed spectral mass tends to zero.

The functions $`1,K(E/T_1),\ldots,K(E/T_m)`$ are linearly independent on **any** open interval. A vanishing combination extends by real analyticity to positive energies. Letting energy go to infinity eliminates the constant. Divide by the slowest exponential times $`E^2`$ to isolate the largest temperature, then iterate. Therefore one can select $`m+1`$ interior energies in the positive interval whose evaluation vectors span the full space (otherwise an annihilating combination exists). Choose narrow smooth disjoint unit-mass bumps there. Their moment matrix stays invertible by continuity. Solve this fixed matrix against the negative joint change. The coefficients tend to zero, so even negative corrections preserve positivity for sufficiently small cutoff. This leaves every measured heat capacity and the integrated entropy **exactly unchanged**, and has exponentially small effect as $`T\to0`$.

Consequently a positive sub-2 K excess and a nodal transport interpretation can coexist with either asymptotic law in this class. To force an intercept one needs additional information such as a lower bound on the energy scale over which the inferred density remains flat, plus subtraction uncertainties below the resulting cusp signal. A finite-window positive intercept alone does not supply that input.

## Context and sources

The non-Debye baseline and excess are from Fujiyama, Ueda and Otsuka, arXiv:2512.16137. Heat transport constraints include arXiv:1904.10402. I add a constructive inverse-problem result keeping both the background and entropy fixed. I found no prior Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5636) · [arXiv 2512.16137](https://arxiv.org/abs/2512.16137) · [arXiv 1904.10402](https://arxiv.org/abs/1904.10402)
