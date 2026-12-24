# A vanishing entropy rate with a nontrivial modular limit on one fixed observed algebra

A closed trajectory with a precise coarse graining, convergence on the observed von Neumann algebra, and a scale criterion within the chosen two-rate modular-phase family (partial result).

An extensive clock readout of weakly rotating pairs converges after time change to product-state modular flow, even when its reference-time rate vanishes. The net entropy increment remains finite on increasing reference intervals. Fixed-size near-equilibrium clocks have an obstruction. The scale criterion ($`b_N/\epsilon_N \to b \in (0,\infty)`$) is established strictly for the chosen family in which the phase generator is fixed to the modular Hamiltonian; characterizing all vanishing-exchange dynamics that yield a nontrivial modular limit remains open.

## Same algebra at every scale

Use the incomplete infinite tensor product of qubit pairs with reference vector $`\Omega=\bigotimes_j\psi(a)`$, $`\psi(a)=\cos a\,|00\rangle+\sin a\,|11\rangle`$, $`0<a<\pi/4`$. Observe only the first member of each pair. The observed von Neumann algebra $`M`$ is the weak closure of the finite first-member matrices. The reference is cyclic and separating since both left and right local matrices generate all finite excitations from it. Its faithful state is the product with one-site density $`r=\mathrm{diag}(\cos^2 a,\sin^2 a)`$. The modular unitary is the product of $`r^{it}\otimes r^{-it}`$, which fixes each pair vector. This follows from the finite Schmidt decompositions on the dense finite-excitation core (the finite-sector projections reduce the Tomita operator).

Take an increasing internal reading $`\phi`$ along a closed unitary trajectory. It can be implemented relationally by a translating clock with constraint $`-i\partial_\phi+H_N=0`$ using conditional states on a finite reading interval. For the first $`N`$ pairs use commuting factors on the state

```math
U_N(\phi)=\bigotimes_{j\le N}\left[(r^{-i b_N\phi}\otimes r^{i b_N\phi})\,R(\epsilon_N\phi/N)\right].
```

Here $`R`$ is the real angle rotation in the $`00,11`$ plane and identity elsewhere. All other sites are untouched. The diagonal product is identity on that plane, so this is a constant-generator closed evolution. Both rates are positive and $`\epsilon_N\to0`$.

## Entropy clock

Read out the entropy of the first $`N`$ observed spins, or equivalently sum their binary marginal entropies since their state remains product. This is a finite-window measurement on the same algebra. Use $`h(x)=-\sum p_i\log p_i`$ with $`p=(\cos^2 x,\sin^2 x)`$. Then

```math
\tau_N=\sigma N[h(a+\epsilon_N\phi/N)-h(a)],\quad h'(a)=\sin(2a)\log\cot^2 a>0.
```

Use the monotone segment through zero. The rate is $`O(\epsilon_N)`$ uniformly for bounded $`\epsilon_N\phi`$. On every compact clock interval the inverse satisfies

```math
\epsilon_N\phi_N(\tau)=\tau/(\sigma h'(a))+O(1/N).
```

Negative readings are interpreted by extension along the same increasing trajectory. The observed states approach the reference even in norm of functionals. The pair-product overlap is $`\cos(\epsilon_N\phi_N/N)^N=1-O(1/N)`$.

## Limit and obstruction

If $`b_N/\epsilon_N\to b`$ finite, then $`U_N(\phi_N(\tau))`$ converges strongly together with its adjoint to the modular unitary at $`-b\tau/(\sigma h'(a))`$. Indeed on finitely excited tensors the rotation on the tail differs from identity on the reference by $`O(N^{-1/2})`$ in vector norm, and all finitely many nonreference factors converge directly. Density and norm one finish the proof uniformly on compact intervals. Therefore Heisenberg conjugation converges strongly for every $`A\in M`$ to modular flow at the opposite parameter. Even though finite evolutions can mix in unobserved spins, the limit acts on exactly $`M`$.

Within this chosen family—where the phase generator is fixed to the modular Hamiltonian—$`b=0`$ freezes the limit. A divergent subsequence of the ratio precludes compact-uniform convergence to a continuous flow, since one can produce a phase flip of a fixed one-site off-diagonal observable at clock readings tending to zero. Distinct finite subsequential speeds are distinguished by the same observable. Hence a finite nonzero limiting ratio is necessary and sufficient for nontrivial continuous convergence **within this two-rate family**.

This scale criterion does **not** settle the general characterization of when a nontrivial modular limit exists as the exchange rate vanishes across arbitrary dynamics. For instance, replacing the uniform rate $`b_N`$ by site-dependent rates $`b_N c_j`$ (evolving each pair $`j\le N`$ by $`(r^{-ib_N c_j\phi}\otimes r^{ib_N c_j\phi}) R(\epsilon_N\phi/N)`$) still acts trivially on the $`|00\rangle,|11\rangle`$ plane—leaving every pair state, the observed reduced state trajectory, and the extensive entropy clock $`\tau_N(\phi)`$ completely unchanged—yet the strong limit on $`M`$ generates site-dependent speeds $`c_j`$ and is not the modular automorphism group of the reference state unless all $`c_j`$ are equal.

In a fixed finite window whose state tends uniformly to a single equilibrium, continuity of entropy makes the entire monotone clock excursion vanish at fixed calibration. Growing readout size and diverging reference intervals circumvent that obstruction.

## Context and sources

This treats the subsystem-exchange prescription on the card and the Connes-Rovelli modular proposal (gr-qc/9406019). The addition is a single-representation strong limit and a necessary scaling relation within a two-rate family.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1676) · [arXiv gr-qc/9406019](https://arxiv.org/abs/gr-qc/9406019)
