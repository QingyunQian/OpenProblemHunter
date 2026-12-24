# A nonlinear gravitational field echo separates two one-query oracles with certainty

A specified post-quantum scalar gravity model, with local mass couplings, a propagating mediator and a finite information-processing task.

An echo on one scalar field packet generates an entangling gate and a source-dependent phase. One call to either of two rotations can then be distinguished perfectly with local readout. The optimal ordinary quantum success probability is 3/4, even allowing unrestricted ancillary systems.

## Model and operational restrictions

Take a finite lattice scalar potential with canonical pairs $`(Q_i,P_i)`$ and set $`\hbar=1`$. Its ordinary static energy with fixed boundary is $`Q^T K Q/2+\sum_i m_i Q_i`$ where $`K`$ is a positive Dirichlet lattice Laplacian. Eliminating the potential gives $`-m^T K^{-1}m/2`$, attractive Newton-type gravity. Quantize the field. The post-quantum rule adds local energy functional $`\chi_i\langle P_i\rangle^2/2`$ to ordinary expectation energy. Variation generates the state-dependent term $`\chi_i\langle P_i\rangle P_i`$ up to scalar. It is a real local self-interaction in the velocity sector.

Specify a gated version with switchable field links and free evolution, local field quadrature controls, and nearest-neighbor swaps of field registers. A two-path mass has two different values of its local mass density at a port (its other path is isolated during that pulse). The mass-potential integral there is a scalar multiple of $`Q_i`$ plus a multiple of $`Z_i Q_i`$. Compensate the common force with a fixed field drive. Exchanging the paths reverses the differential pulse. Thus a packet can acquire a momentum translation proportional to either path bit by visiting its port. The field may be stored by switching off the other terms. These are ideal control assumptions. Neither a direct interaction between masses nor a nonlinear matter gate is supplied.

Use deterministic global state evolution between preparation and final Born readout, with expectations taken on the whole state before any selection. A mixed preparation for this dynamics is specified by its unconditioned density matrix, evolving by the same commutator rule. No branch-conditioned intermediate collapse or nonlinear evolution of arbitrarily chosen ensemble decompositions is used. The oracle is an externally fixed device in each run, not a remotely steered decomposition of one density matrix.

## Echo

Start the packet with zero mean momentum. Put $`S=Z_A+Z_B`$ and $`\mu=\langle S\rangle`$. Translate $`P`$ to $`P+dS`$ by two local visits. Apply for time $`T`$ the isolated field generator $`\lambda P^2/2+\chi\langle P\rangle P`$ and undo the translation. During this shear the momentum mean stays $`d\mu`$. Repeat from the returned packet with $`-d`$ in place of $`d`$. This works even with correlations after the first half, since both $`P`$ after undoing and $`S`$ retain their distributions. All the translated generators commute. Adding them gives a factorized field phase $`\exp(-iT\lambda P^2)`$ and the probe operation

```math
\exp[-i a S^2-2i b\mu S],\qquad a=\lambda Td^2,\quad b=\chi Td^2.
```

Choose $`a=\pi/8,b=\pi/4`$. The first term includes $`\exp(-i\pi Z_AZ_B/4)`$, maximally entangling on two positive X eigenstates. The second implements a nonlinear phase from the same source visits. Four translation rounds with two mass contacts each, two shears and packet transfer along a fixed finite path suffice. Finite-variance Gaussian packet preparation works exactly.

## Task and separation

Use a single call to a promised rotation $`R_y(\pm\pi/6)`$ with equal prior on A. Start both probes in positive X eigenstates. The oracle gives $`\mu=\mp1/2`$. After the echo measure $`Z_A=z`$ and $`X_B=x`$. Conditional on $`z`$ the ratio of B's negative-Z to positive-Z amplitudes is

```math
\exp[i(4az+4b\mu)]=-2z\mu.
```

Thus $`zx=-2\mu`$ identifies the device with certainty, without postselection.

For any ordinary quantum strategy purify its input including all ancillary references. The relative oracle has eigenvalues $`e^{\pm i\pi/6}`$, so the overlap modulus immediately after one call is at least $`\cos(\pi/6)`$. Trace distance is at most $`1/2`$ and cannot increase under subsequent ordinary processing, giving success at most $`3/4`$. A positive X input saturates it with optimal binary measurement. This even grants the comparator more ordinary controls and memory. The improvement requires the nonlinear kinetics stipulated above.

## Context and sources

The gravity information perspective is discussed in 2410.07262. Nonlinear discrimination as a resource is established in 1507.06334. This construction locates the nonlinear term entirely on the gravitational mediator and implements an explicit two-mass echo with a unitary-oracle benchmark.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2476) · [arXiv 2410.07262](https://arxiv.org/abs/2410.07262) · [arXiv 1507.06334](https://arxiv.org/abs/1507.06334)
