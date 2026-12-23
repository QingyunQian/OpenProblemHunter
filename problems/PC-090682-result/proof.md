# Complete phase separation for J/t at least eight via a finite-volume perimeter inequality

Milestone 1 on the periodic square lattice. This leaves the conjecture at arbitrary positive coupling open.

For every even torus the energy exceeds or equals the endpoint chord plus $`(J/8-t)`$ times the expected electron–hole perimeter. Thus $`\delta_{\rm ps}=1`$ for $`J\ge8t`$. For $`J>8t`$ the expected perimeter of any ground state is $`O(L)`$ uniformly in particle number.

## A diluted exchange inequality

Write $`N=L^2`$, $`n=N-h`$ and let $`x`$ be a binary occupation field with $`n`$ ones. Let $`b(x)`$ count undirected mixed bonds. On the full tensor product of spins, put

```math
K(x)=\lambda_{\min}\sum_{\langle ij\rangle} x_i x_j\,\mathbf S_i\cdot\mathbf S_j .
```

The dummy spins at holes tensor the occupation block with an identity. Ordering the occupied fermion modes by site identifies the physical spin operators with these local matrices, since they are even operators.

Cut along two opposite bond seams into congruent half tori. Write $`x^l,x^r`$ for the configurations made by reflecting each half to fill the other. We claim

```math
2K(x)\ \ge\ K(x^l)+K(x^r).
```

Identify the right spin space with the conjugate of the left by reflection and spin reversal (single-spin antiunitary $`i\sigma_y`$ times complex conjugation). The operator has form

```math
A\otimes I+ I\otimes\bar B-\sum_\alpha C_\alpha\otimes\bar D_\alpha .
```

Here $`A,B`$ are internal exchange sums for the left and pulled-back right masks. Index $`\alpha`$ runs over crossing pairs and three components. Each $`C,D`$ is the same component at the matching boundary site multiplied by the respective mask value. The minus sign is from spin reversal. This representation works simultaneously at both seams.

Take a normalized ground vector $`\sum_i s_i u_i\otimes\bar v_i`$ in Schmidt form. Compare with the two normalized vectors obtained by repeating $`u`$ on both sides or $`v`$ on both sides with the same Schmidt coefficients. The internal expectation equals the average of the repeated internal expectations for the two reflected Hamiltonians. For each crossing term, use

```math
-\Re(c_{ij}\overline{d_{ij}})\ge-(|c_{ij}|^2+|d_{ij}|^2)/2
```

with $`c_{ij}=\langle u_i,C_\alpha u_j\rangle`$, $`d_{ij}=\langle v_i,D_\alpha v_j\rangle`$, weighted by $`s_i s_j`$. The right side gives exactly the two repeated crossing terms on averaging. The variational principle proves the claim.

Minimize $`K(x)-|x|K(\mathbf1)/N`$ over **all** masks, breaking ties by least perimeter. Both reflected masks for any cut are also minimizers by the inequality and conservation of average cardinality. Their average perimeter is the old perimeter minus all mixed bonds on the two seams, since internal edges are duplicated and crossing copies match. Any nonconstant minimizer of least perimeter has a mixed edge through which we can cut, a contradiction. Both constant masks have value zero. Thus

```math
K(x)\ge n K(\mathbf1)/N .
```


## The Hamiltonian

Write $`-Ja_L=E_0(L,0)/N=J(K(\mathbf1)/N-1/2)`$. The number of internal occupied bonds is $`2n-b/2`$. Hence the exchange block is bounded below by

```math
J[K(x)-(2n-b/2)/4]\ \ge\ -Ja_L n+Jb/8 .
```

On one bond the projected hopping is zero off the mixed sector. On that sector it exchanges two occupations with matrix element of modulus $`t`$ (including any fermionic sign), separately for each spin and fixed spectator configuration. Its lower bound is minus $`t`$ times the mixed projector. Adding these operator inequalities on the fixed-number space gives

```math
H\ \ge\ -Ja_L n+(J/8-t)\widehat b .
```

No commutation between hopping and perimeter is required.

Conversely choose a mask with complete consecutive rows followed by at most one partly filled row. Its perimeter is at most $`2L+2`$ by counting horizontal and vertical transitions. Take a half-filled ground density matrix averaged over translations and quarter turns, then restrict its spins to this mask by partial trace and put holes outside. Each retained bond has mean singlet weight $`a_L/2`$, and hopping has expectation zero. Thus

```math
E_0(L,h)\le -Ja_L n+Ja_L b(x)/4 .
```

Since $`0\le a_L\le2`$, the squeeze proves the claimed chord in the limit for $`J\ge8t`$ using the problem's half-filled limit. For strict inequality of the couplings, comparison also gives

```math
\langle\widehat b\rangle\le Ja_L(2L+2)/(4(J/8-t)).
```

After translation averaging, any fixed connected window therefore has mixed occupation with probability tending to zero by a union bound. Its limiting occupation law is the mixture of the two constants with weights given by the density. This statement allows multiple macroscopic components.

## A check on the scope

For $`aJ<4t`$, full separation is impossible. Put one electron in the lowest Dirichlet orbital of each of disjoint $`R`$ by $`R`$ boxes separated by a vacant row and column. A product in ordered fermion modes has fixed box numbers and no adjacent electron pairs. Its energy per electron is $`-4t\cos(\pi/(R+1))`$ by separation of variables. For sufficiently large fixed $`R`$ this beats the full chord at density $`(R+1)^{-2}`$ along compatible even sizes. This does not rule out a shorter initial affine interval.

## Context and sources

The proposal describes the numerical large-coupling regime. The argument uses spin reflection positivity in the spirit of Lieb and Schupp. The step here is to reflect just the vector exchange on a variable mask and retain the scalar bond deficit to pay for hopping. No prior solution was located in the Commons search.

[Proposal #5318](https://github.com/OpenRSI-Foundation/physics-commons/issues/5318) · [arXiv math-ph/9910037](https://arxiv.org/abs/math-ph/9910037) · [arXiv cond-mat/9611195](https://arxiv.org/abs/cond-mat/9611195) · [arXiv cond-mat/9912294](https://arxiv.org/abs/cond-mat/9912294)
