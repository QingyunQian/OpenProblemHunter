# Bounded mean energy, a normal limiting state, and positive limiting work

Here is a stronger distinction between a limit of a sequence of cycles and the cycle started in the limiting state. It addresses the role of energy tails in [the no-work result](proof.md). The construction uses one nondegenerate harmonic oscillator, one fixed rank-one projective measurement with its outcomes discarded, and one fixed cyclic drive. It can start in the **ground state**.

Use $`\hbar=\omega=1`$, drop the zero-point constant and write $`H|j\rangle=j|j\rangle`$, $`j=0,1,\ldots`$. Let $`\rho_n`$ be the state after $`n`$ full cycles, $`\sigma_n`$ its post-measurement state and $`E(\rho)=\operatorname{Tr}(H\rho)`$. There is a stationary normal density matrix $`\rho_*`$ of finite energy $`E_*`$ and finite entropy such that

```math
\begin{aligned}
 &\rho_n,\ \sigma_n\longrightarrow \rho_* \quad\text{in trace norm},\qquad
 S(\rho_n),\ S(\sigma_n)\longrightarrow S(\rho_*),\\
 & E(\rho_n)\longrightarrow E_*,\qquad
 E(\sigma_n)\longrightarrow E_*+1,\qquad
 Q_n,\ W_{{\rm out},n}\longrightarrow1 .
 \end{aligned}
```

Mean energy stays uniformly bounded even during the unitary strokes. Every finite cycle involves only states of finite energy moments of every order. In contrast, $`B(\rho_*)=\rho_*`$ for the measurement channel $`B`$, and the exact stationary cycle has zero output. There is no contradiction. Energy is discontinuous along the post-measurement sequence, although entropy converges and the energy change across whole cycles tends to zero.

## 1. Slots in one fixed Hilbert space

For $`k=0,1,\ldots`$ take mutually disjoint finite blocks with the following orthonormal slots.
* a path $`a_0,\ldots,a_k`$,
* a set $`r_0,\ldots,r_{m_k-1}`$ of $`m_k=(k+2)^2`$ additional slots,
* one high slot $`b=|h_k\rangle`$ at level $`h_k=2^{k+2}`$.

Slot names without $`k`$ are local to each block. Initially assign all ordinary slots (the path and the $`r`$ slots) consecutive odd oscillator levels in block order. Thus their energies are $`O((k+2)^3)`$ and the high slots never collide with them. All unused states are spectators. Put $`p_k=2^{-k-1}`$.

For clarity first use the diagonal initial mixture with weight $`p_k`$ in the starting slot $`a_0`$ of each block. It has finite moments of every order and two bits of entropy. The modification for the pure ground state is in Section 4.

## 2. The measurement and the permutation

Make a single complete projective measurement in the orthonormal basis consisting in each block of
1. the path slots $`a_j`$ with $`j<k`$,
2. the two vectors $`(a_k\pm b)/\sqrt 2`$,
3. the discrete Fourier basis of the $`m_k`$ slots $`r_j`$,

and a basis of the unused space. Rank-one projectors are positive Kraus operators with sum of squares $`I`$. On diagonal populations this pinching averages the two entries in the terminal pair and, separately, all entries in the Fourier group. It leaves a diagonal population vector in the slot basis. This follows because the transition moduli in each of the two measured groups are constant. The permutation $`P`$ on the unitary stroke has disjoint cycles

```math
(a_0\ a_1\ \ldots\ a_k\ r_0),\qquad (b\ r_1)
```

and fixes the rest. In particular it sends **both** terminal slots to ordinary slots. Nothing depends on a measurement outcome.

The induced finite transition matrix in each block is doubly stochastic. The path reaches the $`r`$ group, which can send population to the path start, to $`b`$ and to every $`r_j`$ other than $`r_0,r_1`$. The terminal pair sends to $`r_0,r_1`$. This gives irreducibility, and $`r_2`$ has a self-loop. The block therefore converges to its uniform distribution. Write $`d_k=k+2+m_k`$ and let $`I_k`$ be the block projector. The state

```math
\rho_*=\sum_k (p_k/d_k)I_k
```

is fixed by both strokes at their endpoints. Trace-norm convergence of both sequences follows by finite-block convergence with summable tail $`2\sum_{k>K}p_k`$. Their entropies converge as well. For either sequence the entropy is the entropy of the block weights plus the weighted entropies within blocks, bounded in the tail by $`\sum_{k>K} p_k\log d_k`$. All blocks and all measurement projectors are present from the start.

## 3. The energy calculation

Ordinary contributions converge by the polynomial energy bound and $`\sum p_k(k+2)^3<\infty`$. To analyze $`b`$, condition on block $`k`$.

* Through the start of cycle $`n=k`$ (zero-based) the population is exactly at $`a_n`$ for $`0\le n\le k`$.
* At $`n=k`$ the measurement puts half the conditional mass on $`b`$. The permutation puts the two halves on $`r_0,r_1`$.
* At $`n=k+1`$ the measurement averages those halves over the entire $`r`$ group. Every conditional entry is then at most $`1/m_k`$, forever, since all subsequent operations on populations are doubly stochastic.

The pre-measurement high-level energy of block $`k`$ is thus bounded for every $`n`$ by $`p_k h_k/m_k=2/m_k`$. The same bound holds after measurement except when $`n=k`$. At that single step its post-measurement high-level energy is exactly

```math
p_k h_k/2=1 .
```

Since $`\sum_k 2/m_k<\infty`$, dominated convergence applies to all pre-measurement high-level terms, and to the post-measurement terms with the single $`k=n`$ contribution removed. Their limiting sums agree and equal $`\sum_k 2/d_k`$. The removed term is one for every $`n`$. This proves the energy limits and hence

```math
Q_n=E(\sigma_n)-E(\rho_n)\to1,\qquad
 W_{{\rm out},n}=E(\sigma_n)-E(\rho_{n+1})\to1 .
```

In particular the high-level event responsible for the extra unit has probability $`2^{-n-2}`$ and energy $`2^{n+2}`$. The output refers to means. There is neither a typical unit-energy event every cycle nor uniform control of higher moments in $`n`$.

## 4. Starting at the oscillator ground state

This optional change removes even the initial mixture. Let $`g=|0\rangle`$ and $`u=\sum_k\sqrt{p_k}\,a_0^{(k)}`$ using the original slots. These are orthogonal unit vectors. Use instead the slots transformed by the unitary reflection

```math
J=I-|g-u\rangle\langle g-u|.
```

Since $`\|g-u\|^2=2`$, this interchanges $`g,u`$ and fixes all high slots, all $`r`$ slots and all noninitial path slots. Transform the measurement and the permutation by the same basis change, keeping the original physical Hamiltonian $`H`$. In the new slot basis the pure state $`g`$ has precisely the starting amplitudes $`\sqrt{p_k}`$. Rank-one measurement removes the coherences between blocks, so from the first measured state onward the preceding population calculation is exact. The ordinary energy bound still holds for each transformed slot since $`g,u`$ belong to the domain of every power of $`H`$. More precisely $`\|H^s Jv\|\le C_s(1+(k+2)^{3s})`$ for any unit vector $`v`$ among the ordinary slots or in their span in block $`k`$, by the reflection formula. Diagonal populations determine expectations by the diagonal matrix elements in the new basis. This proves the same limiting statements starting from the ground state, with $`E_*`$ evaluated in the transformed blocks.

## 5. A fixed cyclic drive and its regularity

Take a bounded self-adjoint logarithm $`L`$ with $`e^{-i L}=P`$, $`0\le L\le2\pi I`$, by choosing eigenangles separately on each permutation cycle including the two-slot exchanges. Use the new $`P`$ in the ground-state version. Let $`f`$ be a smooth nonnegative unit-integral pulse supported in $`(0,2\pi)`$. Use the same Hamiltonian each cycle.

```math
H(t)=H+ f(t)e^{-iHt}L e^{iHt},\qquad
 U(t)=e^{-iHt}\exp\!\left(-i L\int_0^t f(v)\,dv\right).
```

The Hamiltonian is self-adjoint on $`\mathcal D(H)`$ with a bounded strongly continuous perturbation. The unitary at the end is exactly $`P`$ since all oscillator levels are integers. The Schrödinger equation follows by differentiation on the dense invariant domain $`\bigcap_{s=1}^\infty\mathcal D(H^s)`$ intersected with vectors supported on only finitely many high slots **and** only finitely many $`r_1`$ slots. Indeed the interaction exponential preserves the separate permutation cycles. The ordinary path and $`r_0`$ span in each block has polynomially comparable $`1+H`$ weights within that block in the original slots (the ratio is uniformly bounded, by the consecutive assignment). The reflection preserves all power domains. The free group preserves the stated support restriction. In particular the formulas describe strong evolution on the states used in every finite cycle, or directly on each of the slot vectors in their mixtures.

For a bound during the pulse, before free rotation the ordinary part of each block costs at most $`C p_k(k+2)^3`$. On the high slot the isolated $`(b,r_1)`$ rotation can put at most $`p_k/m_k`$ for $`k<n`$, since the measured state's operator norm there is at most this value. For $`k>n`$ both exchange slots are empty, and for $`k=n`$ the high slot contributes at most $`p_n h_n=2`$. The free factor does not change $`H`$ expectation and the additional control term is uniformly bounded. This proves the uniform mean bound. At each finite $`n`$ only finitely many high slots can occur, and polynomial moments on the ordinary part are summable. In particular the work computed by endpoint differences includes the full change on the unitary stroke.

There is a real lack of uniform energy regularity here. The inverse permutation can take $`r_1`$ of polynomial energy to $`b`$ of exponential energy. Neither a bandwidth bound nor a uniform bound on the time derivative of the control is asserted. For a frequency-only oscillator engine see [the Gaussian construction](gaussian.md), which heats instead.

## 6. A converse for energy-regular inverse drives

To see why this distinction matters, take a general one-step engine at a common nonnegative compact-resolvent Hamiltonian $`H`$. Suppose $`\rho_n\to\rho_*`$ in trace norm and $`E(\rho_n)\to E(\rho_*)<\infty`$. If its drive $`U`$ satisfies

```math
U^\dagger\mathcal D(H^{1/2})\subset\mathcal D(H^{1/2}),
```

then the limiting work is zero. Indeed $`A=(I+H)^{1/2}U^\dagger(I+H)^{-1/2}`$ is bounded by the closed graph theorem. With $`K=(I+H)^{1/2}`$ the positive trace-class operators $`K\rho_nK`$ converge to $`K\rho_*K`$ in trace norm. To see this, compress to a finite energy cutoff, where convergence follows immediately. The total traces converge by hypothesis, so the complementary traces are uniformly small for sufficiently large cutoff and $`n`$. The off-diagonal trace norms are bounded by the geometric mean of the two diagonal traces by Hilbert–Schmidt factorization. Now

```math
K\sigma_n K=A(K\rho_{n+1}K)A^\dagger .
```

Thus $`E(\sigma_n)`$ converges to the energy of the limiting post-measurement state. The same limiting argument applies even if the form-domain operator is defined first on finite spectral cutoffs, since $`K\rho^{1/2}`$ is Hilbert–Schmidt for every finite-energy state. By trace-norm continuity $`\rho_*`$ is fixed by the cycle. The purity argument of [the main proof](proof.md) gives $`B\rho_*=\rho_*`$. This proves the claim. Merely imposing uniform boundedness of the actual stroke energies, even with trace and entropy convergence, does not replace the domain condition, as Sections 1–5 show.

[check.py](check.py) tests the finite doubly stochastic transitions, their communication and self-loop, the exceptional high-level contribution, the uniform bounds on older blocks, and energy accounting by rational arithmetic. The convergence proof uses the infinite direct sum and does not extrapolate from a truncated engine.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
