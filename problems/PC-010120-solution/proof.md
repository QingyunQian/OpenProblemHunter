# Positive asymptotic work from bare measurements in infinite dimension

The positive-work alternative in PC-10120 holds. The two original $`K=1`$ examples are in Sections 1–2 below. In the first, even a **nondegenerate harmonic-oscillator spectrum** suffices. Mean work delivered is exactly $`4\hbar\omega`$ per cycle and the system heats by the same amount. In the second, every cycle has **zero mean stored-energy change**, measurement input and work output both $`\Delta/2`$. Neither state recurs. I also give conditions under which the no-work conclusion does extend.

### Two stronger oscillator results

* [Finite-resolution Gaussian position measurement](gaussian.md). A smooth positive frequency cycle starting from the ground state gives output $`\eta^2/[4(1+\eta)]`$ on every cycle for momentum kick variance $`\eta>0`$ in oscillator units. For a single additive-covariance measurement and affine symplectic drive per cycle, the sharp supremum of asymptotic output divided by input is $`1-1/(2d)`$ on $`d`$ modes. Section 4 of that proof also treats two steps.
* [Bounded energy and trace-norm convergence](bounded.md). A different bare projective measurement on one oscillator has **positive limiting output even with uniformly bounded mean energies and a normal limiting state**. At every finite step all energy moments are finite. Entropies converge to the entropy of the limiting state. Exactly one moving post-measurement term carries an extra unit of mean energy. Starting directly in the limiting state gives zero work. The last section shows why a drive inverse preserving the energy form domain excludes this behavior if cycle-end energy converges to that of the limiting state.

Write $`Q`$ for the energy gain on a nonselective measurement and $`W_{\rm out}`$ for the energy **lost** on the unitary stroke at the common endpoint Hamiltonian $`H`$. Thus the system's change per cycle is $`Q-W_{\rm out}`$. Driving work *on* the system is $`-W_{\rm out}`$. The input discussed here is measurement back-action in the convention of the question. No cost of running a measurement apparatus is subtracted.

## 1. One oscillator

Use units of $`\hbar\omega`$ and omit the constant zero-point energy, so $`H|j\rangle=j|j\rangle`$ for $`j\ge0`$. Label a subset of levels by $`(n,s)\in\mathbb Z\times\{+1,-1\}`$. With $`q=n-s`$, use the level number


```math
j(n,s)=4q^2+d(q,s),\qquad
 \begin{array}{c|cc}
 &s=+1&s=-1\\\hline
 q>0&0&1\\
 q=0&0&3\\
 q<0&2&3
 \end{array}
```


where the table specifies $`d`$. For each positive $`|q|`$ the four labels use four different residues. The two labels at zero use distinct levels and no blocks overlap. This gives an orthonormal family, with no auxiliary Hilbert space to be reset. The point of the residues is
$`d(q,s)+d(-q,-s)=3`$. For any reflection-symmetric diagonal distribution the mean energy is therefore


```math
\langle H\rangle=4\,E[(n-s)^2]+3/2. \tag{1}
```


On this family let $`R`$ exchange $`(n,+)`$ with $`(n,-)`$. Extend it by the identity on unused levels. Make the **two-outcome projective measurement**


```math
M_\pm=(I\pm R)/2,\qquad
 \mathcal M(\rho)=(\rho+R\rho R)/2 .
```


Both operators are positive and $`\sum M_\pm^2=I`$. On diagonal states it redraws $`s`$ as a fair sign independent of $`n`$. This is a description of the nonselective channel, with no readout used. Now drive by the same permutation up to phases on every cycle:


```math
U:(n,s)\longmapsto (n+s,s).
```


It is bijective on the family and acts diagonally on the rest. It is the product $`JR`$ on labels, where $`J(n,s)=(n-s,-s)`$ is also an involution. The auxiliary sign in this notation is a level label, never a measurement outcome.

### Work and energy accounting

Start with equal probabilities of $`(1,+1),(-1,-1)`$. This has finite energy $`3/2`$ and one bit of entropy. It obeys the reflection symmetry $`(n,s)\mapsto(-n,-s)`$, as do all subsequent distributions, before and after each stroke. After $`l`$ cycles $`n`$ is a sum of $`l+1`$ independent fair signs, including the initial one, and $`s`$ is its last sign. This follows directly by applying the two maps. Thus at the start of cycle $`l+1`$,


```math
E[n^2]=l+1,\qquad E[(n-s)^2]=l.
```


The measurement makes $`E[(n-s)^2]=l+2`$. The unitary then makes it $`l+1`$, because the new $`n-s`$ is the old $`n`$. By (1),


```math
\boxed{Q=8,\qquad W_{\rm out}=4,\qquad
 \Delta\langle H\rangle=4\quad\text{on every cycle}.}
```


All states at any finite step have finite support. The output is independent of the cycle index including in the limit. Mean internal energy grows, so this is the nonrecurrent option explicitly admitted by the question. Probability escapes any fixed finite set of levels: the largest atom of a simple symmetric walk tends to zero by the central binomial estimate. The working state has no trace-norm recurrent subsequence. The oscillator has compact resolvent and even a finite partition function at every positive inverse temperature. Finite initial energy and entropy and these spectral properties alone therefore do not suffice.

### A cyclic Hamiltonian realizing the permutation

It is important that the unitary be produced by a fixed cyclic drive. Set $`\hbar=1`$ in the drive formula. On one fixed time interval $`[0,T]`$, take two smooth pulses $`f_1,f_2`$ supported away from the endpoints, with disjoint successive supports and each integral $`\pi/2`$. Use the Schrödinger-picture Hamiltonian


```math
H(t)=H+e^{-iHt}[f_1(t)R+f_2(t)J]e^{iHt}.
```


The perturbation is bounded and strongly continuous with the same schedule every cycle. $`J`$ too is extended by the identity. Both permutations preserve $`\mathcal D(H)`$, since the ratio of $`1+j`$ before and after each permutation is uniformly bounded in both directions. The Hamiltonian is self-adjoint there. In the interaction picture the evolution is explicitly the product of the two pulse exponentials. At the end it is $`(-iJ)(-iR)`$ in that picture, giving exactly the required permutation up to phases after multiplication by $`e^{-iHT}`$. On the states used here all evolution during a stroke is in a finite-dimensional span of paired levels. No work cost of switching is omitted: the total driving work is the endpoint energy difference for this closed unitary stroke. The construction requires level-selective control and uses no restriction to Gaussian drives.

## 2. A fixed mean energy with no state recurrence

For comparison take a **single fixed infinite working space** with orthonormal basis indexed by finite subsets of $`\mathbb Z`$ (positions of ones in a binary string with finitely many ones). Take $`H=\Delta n_0`$ with $`\Delta>0`$ and $`n_0`$ the projection onto a one at site zero. Start at the all-zero vector. Make the projective measurement $`(I\pm X_0)/2`$, where $`X_0`$ toggles bit zero. Drive by the bilateral shift translating all ones one position right. This is a unitary permutation of the finite subsets. It can be realized by the same pulse method: the shift is the product of the two permutation involutions $`j\mapsto-j`$ followed by $`j\mapsto1-j`$ acting on positions. All operators are bounded.

After $`l`$ cycles the state is the uniform mixture on subsets of $`\{1,\ldots,l\}`$. This follows inductively since the origin is empty initially on each cycle, measurement puts a fair bit there and the shift moves it and all previously occupied positions. Hence


```math
E_{\rm start}=E_{\rm end}=0,\qquad
 Q=W_{\rm out}=\Delta/2,\qquad S_{\rm end}=l+1\ {\rm bits}
```


on cycle $`l+1`$. There is no bath, observation of outcomes, fresh subsystem introduced into the Hilbert space, or reset. There **is** an unlimited low-entropy resource in the initial condition and an infinitely degenerate ground space. Entropy grows by one bit per cycle and purity tends to zero. This is stationary energy accounting, not a stationary normal state of the engine. The first example avoids this infinite ground degeneracy.

## 3. Where a no-work theorem survives

Here is a sufficient result separating the examples from a recurrent energy-controlled regime. For density operators let $`\|\cdot\|_2`$ denote the Hilbert–Schmidt norm. Each discrete bare measurement channel $`B`$ is self-adjoint, positive and a contraction on Hilbert–Schmidt space:


```math
\langle X,BX\rangle_2
 =\sum_s\|M_s^{1/2}X M_s^{1/2}\|_2^2\ge0 .
```


Self-adjointness follows by cyclicity, and contraction by the unital Schwarz inequality and trace preservation on positive trace-class inputs. For countably many outcomes one may first use finite partial sums in the quadratic form (bounded by $`\|X\|_2^2`$ by the matrix Cauchy-Schwarz inequality, or $`2m_i m_j\le m_i^2+m_j^2`$ in each spectral representation) and pass to the limit. The same conclusions apply to weak operator integrals of positive Kraus operators defining such a unital trace-preserving map with this form identity. As the spectrum on Hilbert–Schmidt space lies in $`[0,1]`$,


```math
\|\rho-B\rho\|_2^2\le \|\rho\|_2^2-\|B\rho\|_2^2. \tag{2}
```


Unitary strokes preserve purity. Thus the sum of the left sides of (2) over **all** cycles and measurement strokes is bounded by the initial purity. No entropy continuity is needed.

* In any normal stationary cycle, or a finite periodic orbit, every measurement must leave its input unchanged by telescoping. The net work over a period is zero for finite stroke energies. Even trace-norm recurrence to the initial state along a subsequence forces every purity loss to be zero by monotonicity.
* More generally suppose each endpoint Hamiltonian is bounded below with compact resolvent and all pre- and post-measurement states have uniformly integrable energy tails for the corresponding Hamiltonian. After shifting to nonnegative energies this means $`\sup_\rho\operatorname{Tr}\rho H\mathbf1_{H>L}\to0`$ over those states. For fixed $`L`$, $`H\mathbf1_{H\le L}`$ has finite Hilbert–Schmidt norm. By (2) its expectation change at each measurement tends to zero, and the two tails are uniformly small. Hence every measurement input of energy tends to zero. The endpoint energies are uniformly bounded. Telescoping the first law now gives **zero Cesàro work output**, so any limiting work per cycle is zero. If endpoint energies converge, work per cycle itself tends to zero. A uniform moment of order $`1+\epsilon`$ suffices for the tail hypothesis.
* For an actual steady-state convergence criterion, retain the preceding tail assumption. Suppose the first measurement is complete rank-one dephasing in a fixed basis, and $`V=U_K\cdots U_1`$ has every diagonal entry nonzero in that basis. Then the cycle converges in trace norm. Indeed the energy tail gives trace-norm precompactness: if the high-energy probability is $`p`$, compression to the finite-rank low-energy subspace costs at most $`p+2\sqrt p`$ in trace norm by factoring the off-diagonal blocks through $`\rho^{1/2}`$. Take a cluster point $`\rho_*`$. By continuity of the strokes and convergence of purity, every measurement on its forward orbit preserves purity and so acts trivially by (2). Both $`\rho_*`$ and $`\rho'_* = V\rho_* V^\dagger`$ are diagonal by the first measurement. The diagonal entries of $`\rho'_* V=V\rho_*`$ force $`\rho'_*=\rho_*`$ since $`V_{ii}\ne0`$. Trace distance to this fixed point is nonincreasing and has a subsequence tending to zero, proving convergence. Stroke energies converge by the tail assumption. For instance, on an oscillator take number dephasing and fixed nontrivial two-level rotations through angles in $`(0,\pi/2)`$ within each adjacent pair $`(2j,2j+1)`$. Pair masses are conserved, so finite initial mean energy suffices for uniform tails. The same argument works for the stated general $`K`$ criterion without requiring the steps to commute with energy.

In particular the examples evade different hypotheses. The oscillator loses energy tightness, while the bounded example has no finite-rank low-energy cutoff. Small Hilbert–Schmidt changes do not in either case force small changes in the relevant energy expectation. This answers the alternative permitting asymptotic work without recurrence, consistently with the finite-state no-go cited in the README.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
