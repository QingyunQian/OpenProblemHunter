# A bounded autonomous clock produces two good branchings with a complete overlap graph

Explicit counterexample for the Taylor–McCulloch gate criterion. The unitary is a time-independent finite-range Hamiltonian on a fixed-width strip. The two decompositions each have two branches of equal weight.

At two times proportional to system size both gaps are linear. Every later branch has overlap modulus exactly one half with each forward-evolved earlier branch, and the early record persists for a time interval of linear length.

## Local Hamiltonian

Set $`L=8m`$. Put an occupancy bit and two cargo qubits at each clock cell $`0,\ldots,L`$. Initially all sites are empty with zero cargo except cell zero, occupied with cargo $`|+\rangle|+\rangle`$. Two banks $`A,B`$ of $`m`$ bits each start at zero. This is a product of individual qubit states.

On link $`j-1\to j`$, $`1\le j\le L`$, transfer occupancy and both cargo bits to the empty next cell, restoring zero cargo behind. For cargo basis values $`(a,b)`$ the partial isometry on the two cells is

```math
|0,00\rangle|1,ab\rangle\langle1,ab|\langle0,00| ,
```

in left-to-right order. Tensor it with the indicated memory operation below, sum over cargo, add the adjoint and multiply by $`\sqrt{j(L+1-j)}/L`$. Sum these Hermitian link terms for the Hamiltonian.

* During links 1 through $`m`$ flip $`A_j`$ controlled by $`a`$.
* Through link $`5m`$ do nothing further to memory.
* On links $`5m+r`$, $`1\le r\le m`$, flip $`A_{m+1-r}`$ controlled by $`a`$.
* On links $`6m+r`$, $`1\le r\le m`$, flip $`B_r`$ controlled by $`b`$. The remaining links act trivially on memory.

These are local bounded terms. For a literal layout run the first $`m`$ links along a row, the next $`4m`$ out and back on other rows, then the next $`m`$ back above the first row in reverse order. Place each A bit between its two links. Run the last $`2m`$ along a fresh row, with B alongside. Equivalently assign horizontal coordinate increasing from 0 to $`m`$, then increasing to $`3m`$ and returning to $`m`$, then decreasing to zero, then increasing to $`2m`$. Give each of the five segments its own row, joining at corners by links of bounded range. The strip width and link norms stay bounded independently of $`m`$.

## Two records

For each fixed cargo, the states reached by applying the first $`j`$ forward instructions give an invariant weighted path. Indeed the only enabled links are the next forward step and the inverse of the previous step. In that path basis the Hamiltonian is $`2J_x/L`$ in spin $`L/2`$, independently of both cargo bits. One can also see it by restricting $`L^{-1}\sum_{i=1}^L X_i`$ to normalized symmetric weight states. Thus the amplitudes at time $`t`$ are

```math
\sqrt{\binom Lj}(-i\sin(t/L))^j\cos(t/L)^{L-j}.
```

Write $`\chi_{ab}(t)`$ for these four orthonormal evolved basis inputs. The physical state is their sum divided by two.

At $`t_1=\pi L/4`$ use branches $`u_a=(\chi_{a0}+\chi_{a1})/\sqrt2`$. With probability $`1-\delta`$ the path position is in $`[m,5m]`$, where all $`m`$ bits in A equal $`a`$. The binomial mean is $`4m`$, so $`\delta\le2e^{-m/4}`$ by the bounded independent summand tail bound. The same estimate holds for every mean in $`[2m,4m]`$, an interval of times of length proportional to $`L`$.

One Z gate on A therefore gives expectation difference at least $`2-4\delta`$. Any circuit of fewer than $`\lceil m/2\rceil`$ one- and two-qubit gates misses at least one A bit. The two projected good-record components have exactly zero transition matrix element for such a circuit because the untouched bit differs. Restoring the tails changes either matrix element by at most $`2\sqrt\delta`$ by splitting off one tail at a time. For fixed $`0<\epsilon<1/2`$ and large $`m`$ this implies $`C_D(1-\epsilon)=1`$ and $`C_I(\epsilon)\ge\lceil m/2\rceil`$.

At $`t_2=\pi L/2`$ the clock is exactly at the end with a common phase. A is erased and B holds $`b`$ on every bit. Take $`v_b=(\chi_{0b}+\chi_{1b})/\sqrt2`$ there. The same bounds now hold with zero tail. Both pairs are also interconverted by flipping the appropriate cargo bit at each cell conditional on occupancy and updating its record. At the earlier time flipping all A bits suffices on the good part, so interference complexity is at most linear at both test times.

## An overlap obstruction

Let $`U`$ denote the actual propagation from $`t_1`$ to $`t_2`$. Orthonormality gives

```math
\langle v_b,Uu_a\rangle=1/2\qquad\text{for all }a,b .
```

Thus the same two later components each receive two appreciable contributions. The evolved earlier pair now differs only on the final first cargo qubit and is no longer a good pair. No choice of label matching makes these exhibited decompositions into a tree. The clock has advanced to a different endpoint and the final memory differs from the initial one. No external reversal or choice of a late singleton decomposition is involved.

State preparation remains polynomial even at intermediate times. There are at most $`4(L+1)`$ computational words. A binary prefix tree of controlled rotations prepares their amplitudes, with polynomial overhead for decomposing multi-controls. This stays far from the exponential maximum. The overlaps also persist exactly for decompositions defined from the four evolved inputs under perturbation. By the unitary integral equation their norm changes are at most $`t_2\|\Delta H\|`$ per normalized branch, so the strict record margins survive for sufficiently small $`\epsilon`$-dependent constants times $`1/L`$ in total perturbation norm.

## Context and sources

The question and gate proxies are due to Riedel and Taylor–McCulloch. I use the spin-rotation transfer chain of Christandl et al. and local clock propagation as in Hamiltonian computation. The construction uses distinct records on one unidirectional sequence of clock configurations and computes the full overlap matrix. I found no previous Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14040) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494) · [arXiv quant-ph/0309131](https://arxiv.org/abs/quant-ph/0309131) · [arXiv 0802.0886](https://arxiv.org/abs/0802.0886)
