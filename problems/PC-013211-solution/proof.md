# No universal two-argument finite-region estimate

**Answer.** The proposed bounds do not exist under the stated hypotheses. For the conditional mutual information (CMI) version, **each** estimator separately admits counterexamples. Even taking the instantaneous modular Markov defect on the state as the error, the proposed pair of bounds fails. The charge example in fact has small defects for every tripartition, irrespective of geometry.

The quantifiers matter. A function of $`\epsilon,\ell`$ alone with the specified joint limit must work on any sequence of models and lengths with $`\epsilon(\ell)\to0`$, $`\ell\to\infty`$. We give such sequences in the trivial phase. Each individual model is a finite modification of a product system on the infinite plane, has a unique gapped ground state and has **exactly zero A1 violation beyond a finite scale**. Even the interaction range, local dimension, individual term norms and single-site charges can be kept bounded. The gaps need not have a common positive lower bound in these units. This does not address an estimate with extra dependence on a gap, a correlation length or a model-specific onset scale.

We use the bootstrap scale in its usual shield sense [L, Y]: for $`I(U:W\mid V)`$ the two endpoints are separated by a buffer growing with the scale. In the first example the estimate holds simultaneously for all triples with endpoint separation at least any fixed positive fraction of $`\ell`$, with arbitrary conditioning set, including the complementary-region form of A1. Indeed one can use any prescribed diverging minimum separation by choosing the sequence of lengths sufficiently fast. For a pure state the A1 combination $`S_{BC}+S_{CD}-S_B-S_D`$ equals $`I(C:(BCD)^c\mid B)`$. Thin unscaled slits between the endpoints would not measure the buffer width. We also discuss the literal width-$`\ell`$ convention in Section 4.

Write $`D`$ for the exterior of the measuring disk. Use natural logs and the conventions of [L, (2.4)–(2.5)]

```math
J=i\langle[K_{AB},K_{BC}]\rangle,\qquad
 \Sigma=\frac i2\langle[K_{AB},Q_{BC}^2]\rangle .
```

For singular densities $`K_R|\Psi\rangle`$ uses the logarithm on the support. All measured commutators can be evaluated using these vectors. Denote the instantaneous defect by

```math
\|(K_{UV}+K_{VW}-K_V-K_{UVW})|\Psi\rangle\|.
```


## 1. A log-squared effect for the modular commutator

First specify finite pure states, with all spectator spins in a product state. In the one-excitation space of three qubits in $`A,B,C`$, use the ordered basis $`100,010,001`$. Put

```math
u=(1,1,1)/\sqrt3,\qquad v=(1,\omega,\omega^2)/\sqrt3,\qquad
 \omega=e^{2\pi i/3}.
```

Add a qubit outside the disk and use

```math
|\Psi_p\rangle=\sqrt{1-p}\,u|0\rangle_D+\sqrt p\,v|1\rangle_D .
```

Let $`L=\log(1/p)`$ and $`P,R`$ be the rank-one projections on the unit vectors $`(1,-1,0)/\sqrt2`$ and $`(0,1,-1)/\sqrt2`$. Restricted to the one-excitation space,

```math
K_{AB}=L P+M+O(pL),\qquad K_{BC}=L R+N+O(pL),
```

where $`M,N`$ are fixed real symmetric matrices. For example, the $`AB`$ density has weight $`1/3`$ at $`00`$ and its one-excitation block is the mixture with weights $`1-p,p`$ of the outer products of $`(1,1)/\sqrt3,(1,\omega)/\sqrt3`$. Its trace is $`2/3`$, its determinant is $`p(1-p)/3`$, and the small eigenprojection is $`P+O(p)`$ on that block. The small eigenvalue is $`p/2+O(p^2)`$. The other block calculation is identical up to the shift of sites. No unoccupied $`11`$ direction enters the commutator.

On $`u`$, both projections vanish, and the imaginary part of $`\langle Mu,Nu\rangle`$ is zero. Thus the contribution of $`u`$ to the imaginary part of $`\langle K_{AB}u,K_{BC}u\rangle`$ is $`O(pL)`$, without a second logarithm. On $`v`$ the leading coefficient is

```math
i\langle v,[P,R]v\rangle=-2\operatorname{Im}\langle Pv,Rv\rangle
 =\sqrt3/4.
```

Tracing out $`D`$ therefore gives

```math
J(\Psi_p)=(\sqrt3/4)p L^2+O(pL). \tag{1}
```


Use $`m`$ independent copies, $`p=1/(m\log^2 m)`$, with the $`3m`$ inner qubits in a cluster of diameter $`O(m)`$ at the sector junction and the other $`m`$ qubits outside. Take for instance $`\ell=m^3`$ for the disk radius. The estimator is additive on tensor products by the sum rule for modular generators, so

```math
J\longrightarrow\sqrt3/4 .
```

For any CMI whose endpoints are separated by more than the inner cluster diameter at least one endpoint meets only exterior qubits and spectators. Its entropy is at most $`m h(p)`$, with $`h`$ the binary entropy. Consequently

```math
I(U:W\mid V)\le2\min(S_U,S_W)\le 2m h(p)=o(1). \tag{2}
```

This holds even when $`V`$ cuts through the copies. The first inequality follows from the two conditional entropy bounds or from the chain rule. It is uniform over the required supremum, including all larger scales. The distinction between $`p L`$ and $`p L^2`$ is essential to the example.

## 2. The charge estimator with small defects on all regions

Use four logical bits in $`A,B,C,D`$ in that order. Replace each bit by $`M`$ physical qubits in the same region using the two basis states $`|0\rangle^{\otimes M}`$ and $`|1\rangle^{\otimes M}`$. Every physical charge is the occupation projector. Use the normalized state

```math
\sqrt{1-p}\,|1100\rangle+
 \frac{\sqrt p}{2}\big(|1010\rangle+|0110\rangle+|1001\rangle+i|0101\rangle\big),
 \qquad p=M^{-2}. \tag{3}
```

It has charge $`2M`$ exactly. Take $`\ell=M^3`$. For **any** subsystem, even one splitting the repetitions, its density has rank at most five and largest eigenvalue at least $`1-p`$ by the product overlap. Its entropy is at most $`h(p)+p\log4`$. Also

```math
\|K_R|\Psi\rangle\|^2=\sum_j\lambda_j\log^2\lambda_j=O(p\log^2 p)
```

uniformly, since $`x\log^2 x`$ increases from zero for $`0<x<e^{-2}`$ and there are at most four small eigenvalues. Thus every CMI tends to zero and every instantaneous modular Markov defect tends to zero by the triangle inequality.

At the selected partition no logical block is split. The density on the logical $`AB`$ block of weight one in basis $`10,01`$ is

```math
B=\frac p4\begin{pmatrix}2&1-i\\1+i&2\end{pmatrix},
 \qquad \lambda_\pm=p(2\pm\sqrt2)/4.
```

The $`11`$ block is a scalar. On the two-dimensional block $`-\log B`$ is a scalar minus $`g B`$, with

```math
g=\frac{\log(\lambda_+/\lambda_-)}{\lambda_+-\lambda_-}.
```

For $`CD=10`$ the two values of $`Q_{BC}^2/M^2`$ are $`1,4`$, while for $`CD=01`$ they are $`0,1`$. To check the sign, the expectation with a subnormalized two-vector $`w`$ and diagonal entries $`d_1,d_2`$ of $`i[K,\operatorname{diag}(d_1,d_2)]/2`$ is $`-(d_2-d_1)\operatorname{Im}(\bar w_1 K_{12}w_2)`$. Using $`w=\sqrt p(1,1)/2`$ and $`\sqrt p(1,i)/2`$ yields

```math
\Sigma=-M^2 g p^2/8
 =-\frac1{4\sqrt2}\log\frac{2+\sqrt2}{2-\sqrt2}. \tag{4}
```

This fixed nonzero value uses bounded single-site charge. It is the **regional** charge moment that is not controlled by the two proposed arguments.

## 3. Gapped local parents and stability of the examples under approximation

For a single instance the rank-one ground projector construction already works: use $`1-|\Psi\rangle\langle\Psi|`$ on the finite active set and independent product penalties elsewhere. This has finite range for the particular model and gap one. In (3) it commutes with total charge. We give a stronger realization to avoid relying on a range that grows with $`\ell`$.

**Accuracy required.** On any fixed finite set, $`|\Psi\rangle\mapsto K_R|\Psi\rangle`$ is continuous even when the Schmidt rank changes. In coefficient matrix form it replaces singular values $`s`$ by $`-2s\log s`$ with value zero at zero, a continuous singular value transformation (also seen by odd functional calculus on the Hermitian dilation). Entropies, the two estimators and the instantaneous defects are thus continuous. Each finite rectangle has only finitely many assignments of its sites to a region and its complement, or to the parts of a tripartition. Product sites outside it add no entropy or modular vector, and we use zero-charge spectators in their ground state. Thus on a fixed rectangle one may approximate the desired state and product spectators sufficiently closely that **all** the CMI and instantaneous defect values and both selected estimators change by less than any prescribed tolerance, for instance $`1/m`$ or $`1/M`$. No dimension-independent continuity estimate is needed.

**A geometrically local realization.** Here are details of a weighted history-state construction, cf. [BC]. Arrange the output registers along one row through the disk slightly above its center. Use three sectors of opening $`120^\circ`$, the middle sector pointing up. At height $`m`$ above the center the middle sector has an interval of length $`2\sqrt3 m`$ and either adjacent sector can hold $`m`$ sites within horizontal distance $`4m`$ of the center. Put the exterior qubits beyond the disk on the same row. The same arrangement works with $`M`$ in place of $`m`$.

A finite nearest-neighbor circuit on this row prepares the desired state from a product state. For (3) all gates can preserve charge. For example, use neutral workspace to prepare the five amplitudes in a label register. Starting from a fixed occupation string of weight $`2M`$, make label-controlled swaps of occupation bits to produce the five distinct strings. Erase the label by reversibly computing it from the string, leaving the workspace clean. This last operation uses occupation bits only as controls. Neutral and charged registers can be routed separately by adjacent swaps of like registers. For Section 1 one may take all involved qubits neutral. A constant-sized neutral and charged register at each row site suffices by adding workspace columns if needed.

Take a rectangle with one row for each circuit layer and an extra output row. Use a fresh copy of the data tracks in each row, initialized empty except for the specified first input. A sweep of a row performs disjoint adjacent gates and transfers the processed data by vertical swaps into the next row. More precisely, traverse successive rows in alternating directions. At the first endpoint of a two-site gate perform that gate and swap the current site with the fresh site below. At the second endpoint perform just its vertical swap. A one-site gate is handled at its own position. This gives a list of unitaries $`U_j`$, each on a bounded neighborhood of the current site. At the end all data outside the output row are reset to empty.

Use one neutral clock bit per swept position in this snake order. The illegal pattern $`01`$ on adjacent clock bits is penalized, so legal strings are $`1^t0^{T-t}`$, $`0\le t\le T`$, where $`T`$ is the number of swept sites. Use fixed virtual end bits 1 and 0. For step $`j`$ the two local clock patterns $`100,110`$ on its predecessor, current and successor occur on legal strings precisely at times $`j-1,j`$. On this local two-pattern block use the positive projector with quadratic form

```math
\frac{\|b_{j-1}\psi_{110}-b_j U_j\psi_{100}\|^2}
 {b_{j-1}^2+b_j^2}
```

and zero on other patterns, for any prescribed positive weights $`b_t`$. The end steps omit the virtual bits. Every input register is checked by its product-state penalty conditioned on a clock bit being 0, the bit of the **first** step that uses it. For a gate pair in the first row this is the first visited endpoint for both registers. In a fresh row it is at the vertical swap above. These checks are therefore also local.

All terms have bounded diameter and norm, each site participates in only boundedly many, and the tests commute with total charge in the charged version. A common zero has no illegal clock strings. Its data amplitudes satisfy the successive propagation equations, and the input checks at time zero leave a unique product input. Conversely the resulting history satisfies all checks because a register remains untouched until its first use. This gives a unique zero-energy state. Finite dimensionality gives a strictly positive gap for this rectangle with the chosen weights. Use independent on-site penalties elsewhere. The full plane system then has positive gap and a unique ground state.

With the rectangle and circuit fixed, choose $`b_T`$ sufficiently large relative to the other weights that the normalized history is as close as required to the final data with a product clock. This proves the asserted approximation. Beyond the diameter of the rectangle no separated endpoints can both meet it, giving exact A1 and the exact modular Markov equation. Thus the violation function for **each** constructed system decays to zero.

**Transport.** Every one of these Hamiltonians is product outside a finite rectangle. Its bulk phase has $`c_-=0`$ and, in the symmetric construction, $`\sigma_{xy}=0`$. For example the isolated finite Hamiltonian can first be flattened to its excited-space projector by linear interpolation, then rotated to a product ground state within the same total charge sector, then unflattened to on-site penalties. This is a gapped path for each model, supported on a finite set, with the symmetry preserved when present. Equivalently the modifications leave no channel on a distant edge or through the bulk for transport. Equations (1)–(4) therefore measure actual errors, which remain bounded away from zero after the arbitrarily accurate local realization.

## 4. Scale conventions and conclusion

In particular, (1)–(2) refute a uniform $`F_J`$ for CMI, and (3)–(4) refute a uniform $`F_\Sigma`$ even for simultaneous small CMI and small instantaneous defect. For a prescribed slower growing minimum separation in the CMI version just take $`\ell`$ so large that it exceeds the requirements of the placement and the minimum separation is larger than the inner cluster diameter.

There is also a simple obstruction for **both** defect conventions when the buffer thickness tested is literally at least the disk radius $`\ell`$. In units of that radius, place one three-site cluster at $`(0.42,0.23),(0,0.43),(-0.42,0.23)`$, with the exterior site at $`(0,1.01)`$, rounding after dilation. The indicated sectors contain the three sites in order and all four sites have mutual distances below $`0.9`$ in these units. Use a single copy of Section 1 with a fixed sufficiently small $`p>0`$ so (1) is nonzero. No endpoints separated by $`\ell`$ both meet the cluster, so both defects vanish for every such triple. The finite projector parent already suffices for this observation. If positive rather than zero errors are desired one can tensor in a weakly entangled spectator pair at separation $`3\ell`$, with Schmidt weights $`1-\delta,\delta`$ tending to $`1,0`$. Its modular vectors and entropies tend uniformly to zero, and it contributes zero commutator. This extra geometric observation is not used for (1)–(4).

The counterexamples concern the **uniform joint limit in the question**. They do not contradict estimates for changes under deformations with explicit dimension, charge or other prefactors [Y]. Nor do they assert that a fixed Hamiltonian with an independently controlled correlation length fails to have the desired large-disk limit.

## References

* [L] Li, Lin, McGreevy and Shi, [Strict area law entanglement versus chirality](https://arxiv.org/abs/2408.10306), Fig. 1 and equations (2.2)–(2.5).
* [Y] [Modular commutator as a robust topological invariant and approximate Markovianity](https://arxiv.org/abs/2609.09019), Sections 1–2, buffer width, modular defect and deformation invariance.
* Gass and Levin, [Many-body systems with spurious modular commutators](https://arxiv.org/abs/2405.15892), earlier trivial-phase examples. Here the supremum of the CMI defects is required to be small at the tested scales.
* [BC] Bausch and Crosson, [Analysis and limitations of modified circuit-to-Hamiltonian constructions](https://arxiv.org/abs/1609.08571), weighted history states. Section 3 gives the specific bounded-range implementation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
