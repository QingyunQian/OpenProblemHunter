# A double local support test certifies a direct encounter even with prior entanglement

A sufficient condition from the two-body reduced trajectory, allowing both parties to be mixed and entangled with earlier partners. There is also a finite-window version with an explicit error budget.

Simultaneous leakage into two locally empty sectors has quadratic probability onset for a direct interaction but at most quartic onset for any bounded Hamiltonian made of terms individually missing one of the parties. A nonzero quadratic coefficient lower-bounds the joint coupling norm squared.

## Operational test

Use finite subsystems and set $`\hbar=1`$. Write $`A`$ for the observer, $`B`$ for the candidate, and $`E`$ for everything else. At an arbitrary time zero let $`Q_A,Q_B`$ be nonzero projectors in the kernels of the respective marginal states, and freeze them. They need not correspond to fresh pure subsystems. Monitor

```math
p(t)=\operatorname{Tr}[(Q_A\otimes Q_B)\rho_{AB}(t)] .
```

Declare an encounter if $`\limsup_{t\downarrow0}p(t)/t^2>0`$. For a continuous Hamiltonian this detects a simultaneous term already at zero. For bounded measurable dynamics it certifies one in every sufficiently short interval along a sequence approaching zero. In the absence of simultaneous terms one must have

```math
H_0(t)=H_{AE}(t)\otimes I_B+ I_A\otimes H_{BE}(t)
```

with the natural ordering of factors. This allows arbitrary common mediators, preexisting entanglement, and arbitrarily frequent switches. No edge from $`A`$ to $`B`$ is inferred just from increasing correlations.

## Proof and quantitative witness

Purify the initial state with an inert reference and denote its vector by $`\Psi`$. Put $`P=(I-Q_A)\otimes(I-Q_B)`$ and $`Q=Q_A\otimes Q_B`$, extending by identities. Positivity implies $`P\Psi=\Psi`$ even for a globally entangled state. Each summand missing a party has $`QH_0P=0`$ as an operator identity. For bounded dynamics, writing $`b=\int_0^t\|H(s)\|\,ds`$, the integral equation and unitarity give

```math
\left\| U(t)-I+i\int_0^t H(s)ds\right\|\le b^2/2 .
```

Indeed $`\|U(s)-I\|\le\int_0^s\|H(r)\|dr`$. Thus for every decomposition $`H=H_0+V`$,

```math
\sqrt{p(t)}\le \int_0^t\|QV(s)P\|ds+b^2/2 .
```

In particular every indirect model with bounded rates has $`p(t)=O(t^4)`$. At continuity points the limit of $`p(t)/t^2`$ equals $`\|QH(0)\Psi\|^2`$. Its square root lower-bounds the operator-norm distance of $`H(0)`$ from the linear space of indirect Hamiltonians. In finite dimension a differentiable propagator at zero suffices for the zero versus nonzero limit even without the uniform quartic estimate.

For an approximate empty-sector test set $`\delta_A=\operatorname{Tr}Q_A\rho_A(0)`$ and likewise for $`B`$. Now $`\|(I-P)\Psi\|\le\sqrt{\delta_A+\delta_B}`$. Apply the previous operator estimate on $`P\Psi`$ and use unitarity on the remainder. In a window with $`b\le b_*`$ a certified integrated coupling lower bound is

```math
\int_0^t \|V(s)\|ds\ge
 \left[\sqrt{p_{\rm low}(t)}-\sqrt{\delta_A^{\rm up}+\delta_B^{\rm up}}- b_*^2/2\right]_+ .
```

The superscripts indicate experimental bounds. This version uses endpoint populations and a dynamical norm budget. A scalar energy shift may be removed. The infinitesimal test requires no supplied numerical budget.

## Positive and negative controls

Take two qutrits each maximally entangled on levels 0 and 1 with its own earlier qubit record. Both local entropies are $`\log 2`$, and the empty levels are 2. The coupling $`g(|22\rangle\langle00|+\mathrm{h.c.})`$ gives $`p(t)=\sin^2(gt)/4`$. Thus even two observers with earlier records pass the test. This example also generates entanglement between them. Partial transpose sends the $`00,22`$ coherence into the empty $`02,20`$ block, giving a negative eigenvalue whenever $`\sin(gt)\cos(gt)\ne0`$.

If $`B`$ is entangled with the actual partner of $`A`$ and never touched, its empty population stays zero. If both parties interact with a shared mediator separately, they can even populate the double sector. On the displayed input, consecutive equal-duration local pulses rotating $`0\leftrightarrow2`$ on $`A`$ then on $`B`$ give $`\sin^4(gt/2)/4`$, illustrating the allowed quartic order. A three-level path through an intermediate mediator excitation likewise requires two insertions.

Full support can make directness unidentifiable. For example if $`B`$ is maximally entangled with an outside copy, a controlled Hermitian coupling $`Z_A\otimes Z_B`$ can be replaced by $`Z_A\otimes Z_{\rm copy}^T`$ with identical vector trajectory on a product of the Bell pair and any state of $`A`$ and its records. This follows by transposing each power through the Bell vector. The sufficient criterion deliberately makes no inference in that case.

## Context and sources

Piazza supplies the coincidence question and the indirect EPR example. The test below uses only support populations and an order-of-onset bound, without choosing a mixed-state entanglement measure. I found no prior Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14686) · [arXiv hep-th/0506124](https://arxiv.org/abs/hep-th/0506124)
