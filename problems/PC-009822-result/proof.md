# An exact low-expectation logical string using coherent defect transport

The expected-energy barrier in condition (2) for stabilizer-mediated planar codes, including bounded-depth dressings and unbounded mediator energy subject to finite string energies.

An exact logical flip can be implemented with maximum excess expectation at most $`\delta+C E/m`$ using $`O(mL)`$ bounded-range gates, for any integer $`m\ge2`$. Here $`\delta`$ is the band width and $`E`$ bounds the energy on the string-prefix spaces. In particular a diverging definite-defect potential need not protect the expectation barrier, even at zero perturbation.

## Hypotheses and range

Let $`\mathcal C`$ be a two-dimensional spectral band with energies in $`[E_0,E_0+\delta]`$. Take a planar surface-code path of $`r=\Theta(L)`$ edges between condensing boundaries. Write $`P_j`$ for its single-edge Pauli, $`D_j=P_j\cdots P_1`$, and $`D_r=X`$ on the band, a logical Pauli interchanging two orthogonal codewords. The band has vacuum syndrome. On $`D_j\mathcal C`$, $`1\le j<r`$, only the interior check $`S_j`$ at the moving end is negative among the path checks. The path is simple. The same construction on a noncontractible closed path retains one stationary defect, with $`S_j`$ testing the other end. Thus an actual branch contains defects separated by order $`L`$ at intermediate steps. A planar annular code also permits this closed version.

These are exact hypotheses. They hold for a Hamiltonian coupling local commuting surface-code checks to a mediator with the ground doublet in the vacuum block and the same mediator vector for both logical states. Check-preserving local terms of bounded support in the vacuum block cannot distinguish those logical states for large distance: their Pauli expansions compress to scalars on the code, entrywise in mediator indices. They also hold after conjugation of the construction by a uniformly bounded-depth local circuit. Let $`E`$ bound the quadratic form of $`H-E_0`$ on unit vectors in each prefix space. In a bounded spin model this is at most twice the sum of local norms, and in the undressed Pauli construction it is at most $`\delta+O(r)`$ by summing only terms touching the string. For bosons we require only finiteness on the stated finite-dimensional spaces, without a uniform bound.

## Two rotations sharing a transported excitation

For $`2\le j<r`$ apply $`P_j`$ conditional on exactly one of $`S_{j-1},S_j`$ being negative. This is unitary since the condition commutes with $`P_j`$. It fixes the vacuum and advances the prefix $`D_{j-1}`$ to $`D_j`$. Write $`W`$ for their ordered product. Thus $`W`$ fixes $`\mathcal C`$ and $`W D_1=D_{r-1}`$ there.

On the direct sum of vacuum and first-prefix spaces, identify the second copy by $`P_1`$. Use generators

```math
A=iP_1,\qquad B=W^\dagger S_{r-1}P_r W .
```

The endpoint generator is anti-Hermitian since the check anticommutes with the Pauli. In the two-copy notation these have blocks

```math
A=\begin{pmatrix}0&iI\\ iI&0\end{pmatrix},\qquad B=\begin{pmatrix}0&X\\-X&0\end{pmatrix}.
```

Indeed $`P_r`$ on vacuum is $`D_{r-1}X`$, and on $`D_{r-1}`$ it gives $`X`$ with vacuum syndrome. Both square to minus identity and anticommute. Their product acts as $`-iX`$ on vacuum. Pulsing $`B`$ uses $`W`$, a single endpoint pulse, then $`W^\dagger`$, so only bounded-range gates are involved.

## Exact small loop and error budget

Choose $`g=\pi/(2m)`$, $`u=\arcsin\sqrt{\sin g}`$, $`v=\arctan(\tan u\cos u)`$. Then

```math
e^{-vB/2} e^{u A/2} e^{u B} e^{-u A/2} e^{-vB/2}=e^{g AB}.
```

The middle three factors give $`\cos u+\sin u(B\cos u+AB\sin u)`$. The outer factors leave the $`AB`$ term alone and rotate the scalar and $`B`$ coefficients to $`(\cos g,0)`$. Each loop starts and ends in the band. Repeating $`m`$ times gives exactly $`-iX`$.

The norm outside the band during one loop is at most the sum of absolute pulse angles, $`2u+v\le3u`$, since each generator has norm one. At an internal transport gate the outside vector is simply moved to the next prefix with the same norm. Such a conditional swap can also be interpolated by a local exponential fixing vacuum and mixing only adjacent prefixes. For that optional continuous interpolation the bound on energy on a sum of two orthogonal prefixes is $`2E`$ by form Cauchy–Schwarz. There are no cross terms with vacuum because the band is spectral. Therefore the excess expectation is bounded by $`\delta+18E u^2\le\delta+ (18\pi^3/8) E/m`$. There are at most $`m(6r+5)`$ gates, with no approximation to the logical endpoint.

In particular, the infimum at fixed size is bounded by the band width. A uniform polynomial energy bound needs only polynomial gate count for inverse-polynomial excess over that width. Since robustness includes zero perturbation, a family satisfying the hypotheses cannot have both properties in the question under this coherent expectation convention. The same statement says nothing about the lifetime of a bath-driven memory. Postselecting the transported branch would divide away the small probability that controls this estimate.

## Context and sources

The thermal memory review and the perturbative-instability paper concern energetic protection. Ground-state connectivity motivates distinguishing gate paths from a Pauli barrier. The construction below is a syndrome-resolved coherent transport circuit with exact cancellation, requiring neither an extra control register nor a change to the Hamiltonian. No earlier Commons submission was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9822) · [arXiv 1411.6643](https://arxiv.org/abs/1411.6643) · [arXiv 1409.3182](https://arxiv.org/abs/1409.3182) · [Source 3](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.91.032303)
