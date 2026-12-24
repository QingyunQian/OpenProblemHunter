# A nonlinear gravitational field echo separates two one-query oracles with certainty

A specified post-quantum scalar gravity model, with local mass couplings, a propagating mediator, and a finite one-query information-processing task (partial result).

An echo on one quantized scalar field packet with a postulated local velocity nonlinearity generates a source-dependent phase (and optionally an entangling gate) that separates two one-query rotations with certainty, compared to the optimal ordinary quantum success probability of 3/4 even with arbitrary ancillas. Crucially, probe entanglement is **not** needed for this advantage: setting $`a=0, b=\pi/4`$ reduces the probe operation to a product of local rotations, yet measuring $`Y`$ on probe B alone still identifies the oracle with certainty. Thus this partial result shows that the postulated mediator nonlinearity—rather than gravitationally generated entanglement between the probes—drives the finite one-query advantage in this lattice model.

## Model and operational restrictions

Take a finite lattice scalar potential with canonical pairs $`(Q_i,P_i)`$ and set $`\hbar=1`$. Its ordinary static energy with fixed boundary is $`Q^T K Q/2+\sum_i m_i Q_i`$ where $`K`$ is a positive Dirichlet lattice Laplacian. Eliminating the potential gives $`-m^T K^{-1}m/2`$, attractive Newton-type gravity. Quantize the field. The post-quantum rule adds local energy functional $`\chi_i\langle P_i\rangle^2/2`$ to ordinary expectation energy. Variation generates the state-dependent term $`\chi_i\langle P_i\rangle P_i`$ up to scalar. It is a real local self-interaction in the velocity sector.

Specify a gated version with switchable field links and free evolution, local field quadrature controls, and nearest-neighbor swaps of field registers. A two-path mass has two different values of its local mass density at a port (its other path is isolated during that pulse). The mass-potential integral there is a scalar multiple of $`Q_i`$ plus a multiple of $`Z_i Q_i`$. Compensate the common force with a fixed field drive. Exchanging the paths reverses the differential pulse. Thus a packet can acquire a momentum translation proportional to either path bit by visiting its port. The field may be stored by switching off the other terms. These are ideal control assumptions. Neither a direct interaction between masses nor a nonlinear matter gate is supplied.

Use deterministic global state evolution between preparation and final Born readout, with expectations taken on the whole state before any selection. A mixed preparation for this dynamics is specified by its unconditioned density matrix, evolving by the same commutator rule. No branch-conditioned intermediate collapse or nonlinear evolution of arbitrarily chosen ensemble decompositions is used. The oracle is an externally fixed device in each run, not a remotely steered decomposition of one density matrix.

## Echo

Start the packet with zero mean momentum. Put $`S=Z_A+Z_B`$ and $`\mu=\langle S\rangle`$. Translate $`P`$ to $`P+dS`$ by two local visits. Apply for time $`T`$ the isolated field generator $`\lambda P^2/2+\chi\langle P\rangle P`$ and undo the translation. During this shear the momentum mean stays $`d\mu`$. Repeat from the returned packet with $`-d`$ in place of $`d`$. This works even with correlations after the first half, since both $`P`$ after undoing and $`S`$ retain their distributions. All the translated generators commute. Adding them gives a factorized field phase $`\exp(-iT\lambda P^2)`$ and the probe operation

```math
\exp[-i a S^2-2i b\mu S],\qquad a=\lambda Td^2,\quad b=\chi Td^2.
```

Choose $`a=\pi/8,b=\pi/4`$ if one wishes to pair the nonlinear phase with a maximally entangling $`\exp(-i\pi Z_A Z_B/4)`$ gate on two positive-$`X`$ eigenstates. However, the entangling term is **not required** for the one-query advantage: setting $`a=0, b=\pi/4`$ (i.e., turning off the linear kinetic term $`\lambda=0`$ while keeping the nonlinear velocity term $`\chi\ne 0`$) reduces the probe operation to the completely factorized product of local rotations

```math
\exp[-2i b\mu S] = \exp(-i\tfrac{\pi}{2}\mu Z_A)\otimes\exp(-i\tfrac{\pi}{2}\mu Z_B),
```

which creates zero entanglement between A and B. Four translation rounds with two mass contacts each, two shears and packet transfer along a fixed finite path suffice. Finite-variance Gaussian packet preparation works exactly.

## Task and separation

Use a single call to a promised rotation $`R_y(\pm\pi/6)`$ with equal prior on A. Start both probes in positive X eigenstates. The oracle gives $`\mu=\mp1/2`$.

- **With $`a=\pi/8, b=\pi/4`$ (entangling echo):** Measure $`Z_A=z`$ and $`X_B=x`$. Conditional on $`z`$, the ratio of B's negative-$`Z`$ to positive-$`Z`$ amplitudes is $`\exp[i(4az+4b\mu)]=-2z\mu`$, so $`zx=-2\mu`$ identifies the device with certainty without postselection.
- **With $`a=0, b=\pi/4`$ (non-entangling product echo):** Probe B receives the local rotation $`\exp(-i\tfrac{\pi}{2}\mu Z_B)|+_X\rangle_B = e^{\mp i\pi/4}|\pm_Y\rangle_B`$ (sign matching $`2\mu=\mp 1`$). Measuring $`Y`$ on B alone yields $`y_B=2\mu`$ with probability $`1`$, identifying the oracle with certainty using zero probe entanglement and no readout on A.

Thus the finite one-query separation comes entirely from the postulated local nonlinear term on the mediator, not from its capacity to entangle the two masses.

For any ordinary quantum strategy purify its input including all ancillary references. The relative oracle has eigenvalues $`e^{\pm i\pi/6}`$, so the overlap modulus immediately after one call is at least $`\cos(\pi/6)`$. Trace distance is at most $`1/2`$ and cannot increase under subsequent ordinary processing, giving success at most $`3/4`$. A positive X input saturates it with optimal binary measurement. This even grants the comparator more ordinary controls and memory. The improvement requires the nonlinear kinetics stipulated above.

## Context and sources

The gravity information perspective is discussed in [arXiv:2410.07262](https://arxiv.org/abs/2410.07262), and nonlinear state discrimination as a computational resource is established in [arXiv:1507.06334](https://arxiv.org/abs/1507.06334). In gravitational physics specifically, Fox, Karamchedu, and Mygdalas, *"Semiclassical Gravity Efficiently Solves NP-Complete Problems"* ([arXiv:2606.14806](https://arxiv.org/abs/2606.14806), June 2026), already demonstrate that the mean-field nonlinearity of the semiclassical Einstein field equations on a massive non-relativistic qubit discriminates nearby qubit states to solve NP-complete problems in polynomial time. Compared with that semiclassical-Einstein single-qubit construction, the present partial result specifies a quantized lattice scalar mediator with a local velocity self-interaction coupled to two localized mass probes, gives an exact finite one-query unitary-oracle benchmark ($`1`$ vs the ancilla-assisted linear quantum ceiling $`3/4`$), and isolates—via the $`a=0, b=\pi/4`$ product-echo protocol—that the mediator nonlinearity itself rather than probe entanglement produces the one-query advantage.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2476) · [arXiv 2410.07262](https://arxiv.org/abs/2410.07262) · [arXiv 1507.06334](https://arxiv.org/abs/1507.06334) · [arXiv 2606.14806](https://arxiv.org/abs/2606.14806)
