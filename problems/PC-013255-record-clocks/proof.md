# Redundant records, equilibration and local recoherence have different clocks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Answer under the hypotheses of PC-13255

There is **no universal ordering** for the local observables of bounded spatial diameter. Even with an autonomous Hamiltonian, an initial product state, a fixed qubit geometry and a product Gibbs benchmark, one can prescribe the loss of exact spatial redundancy before, at, or after local equilibration. One can independently delay local recovery of interference after the loss, or suppress it throughout an arbitrarily long equilibrium epoch. In fact two dynamics with exactly the same uninterrupted pure-state trajectory can disagree on local recovery of interference. A stronger equilibrium test on unions of distant regions changes the ordering constraint.

Here are precise conventions. Fix a ring and take all windows of at most $w$ consecutive qubits and their subsets. A current redundant label is a nonconstant common measurement outcome obtainable perfectly in two or more disjoint windows. Our positive examples have arbitrarily many copies. Local thermalization on an epoch means that **every** such window has the infinite-temperature Gibbs marginal $I/d$ there, or is close in trace distance when a tolerance is given. We also test all unions of two disjoint windows separately. This keeps the equilibrium premise of [the question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13255) valid at late times even in the stronger sense. Infinite temperature avoids imposing factorization on general Gibbs states, an issue raised in [#2921](https://github.com/OpenRSI-Foundation/physics-commons/issues/2921).

For a label first recorded at time one, compare the uninterrupted state with a second experiment that dephases this label once at time one, then uses identical dynamics. Local recoherence means that a later local measurement distinguishes the experiments. This is an operational interference test. Without a restriction on readout the norm of their difference is conserved. The two individual branch vectors also remain orthogonal under any common unitary. Erasing a current readout cannot merge such vectors into one.

The conclusions below concern finite equilibration epochs and arbitrarily accurate continuous plateaus, as appropriate to finite isolated systems with recurrences. No finite-range, genericity or eigenstate-thermalization hypothesis is made in the question. The Hamiltonians constructed here are designed and spatially nonlocal.

## 1. Constraints that do follow from the definitions

If a perfect record of the original label remains in a window disjoint from a probe, the probe cannot see interference between those alternatives. Insert the orthogonal record projectors on both sides of the probe in each cross term. They commute through it and their product is zero. Thus two copies protecting every local probe by at least one disjoint copy suffice for invisibility.

A product marginal on two regions prevents a shared random outcome even for arbitrary local POVMs. More quantitatively, if the joint state is within trace distance $\eta$ of the product of its marginals, perfect readout of a common label with probabilities $p$ requires
$$
 1-\sum_a p_a^2\le\eta,
$$
by testing disagreement against the product. If each decoder has error at most $\delta$ relative to a common balanced bit, then
$$
 1/2-2\delta^2\le\eta+2\delta .
$$
Indeed each marginal differs from a fair bit by at most $\delta$, so the product disagreement is at least $1/2-2\delta^2$. The actual disagreement is at most $2\delta$. Closeness within $\epsilon$ to a prescribed product implies $\eta\le3\epsilon$ by marginal contraction and the triangle inequality.

In particular if thermalization includes all distant **pairs** at product equilibrium, balanced redundancy must disappear by then. The single-window condition does not give that conclusion.

## 2. States on separated columns

Write a ring of $rB$ qubits in row-major order as $r$ rows and $B>w$ columns. Take odd $r\ge7$. Two distinct sites of any one column are at least $B$ steps apart, so a window sees at most one site per column. Use external tensor products across columns.

Within a column let
$$
 G=2^{-r/2}\sum_{x\in\{0,1\}^r}(-1)^{\sum_j x_jx_{j+1}}|x\rangle,
 \qquad G'=Z^{\otimes r}G,\qquad
 R_\pm=(|0^r\rangle\pm |1^r\rangle)/\sqrt2 ,
$$
with indices cyclic. Both $G$ and $G'$ are maximally mixed on any one or two sites. Moreover the cross operator $|G\rangle\langle G'|$ reduces to zero on any such set.

For a direct proof let $A$ be the binary adjacency matrix of the cycle. A Pauli $X^a Z^b$ has nonzero expectation in $G$ only for $b=Aa$, by summing the linear character remaining after translating the quadratic phase by $a$. For one flipped site this requires both its neighbors. For two flipped sites there is a neighbor outside that pair adjacent to just one of them, whether the sites are adjacent, at distance two, or farther apart. Thus only the identity can contribute at support size at most two. For the cross term one would need $b+\mathbf 1=Aa$. The union of two sites and their neighbors has at most six sites, so this is impossible. Finally $G$ is orthogonal to $|+\rangle^{\otimes r}$ since flipping all bits negates the sign for odd $r$.

Use one record column, one spectator, and sufficiently many additional columns for a clock. For a chosen period $P$ let $C_0$ be a product of plus states on the clock. For $1\le t<P$ let $C_t$ encode the binary expansion of $t$ by $G,G'$ on separate columns with an additional guard column always equal to $G$. The guard makes all these clock states orthogonal to $C_0$. Distinct positive labels are orthogonal with vanishing off-diagonal reduction on a union of two windows. Unused columns can be included as further guards. One can increase $w$ with volume by increasing $B$.

## 3. Two freely chosen times

Choose integer $2\le a,b<P$. Specify the actual pure states $\Psi_t$ at consecutive integer times.

* At zero use a product state with $C_0$ and all other qubits zero.
* At $1\le t<P$ use $C_t$, record column $R_+$ for $t<a$ and $G$ thereafter, and spectator $|0^r\rangle$ for $t<b$ and $G$ thereafter.

For $1\le t<a$ there are $r$ disjoint perfect copies of one balanced bit. These copies give precisely two orthogonal branch components by projection on any single record qubit. From $a$ onward the joint marginal on **every** two disjoint windows is a product, because the two-site column marginals then factor even if the spectator is still pure. No further nonconstant redundant label exists in that epoch. Single-window thermality holds exactly from $b$ onward, since the spectator is the only obstruction. Thermality on all pairs holds from $\max(a,b)$ onward. Thus the prescribed ordering is exact at sample times. The duration between either transition and the other can be arbitrarily large.

The number of branches need not keep increasing until record loss. During the entire first epoch there is only one independent shared bit. To see this take any two disjoint windows. Their reduced state is a mixture of two product states indexed by that bit, since they see at most two of the $r$ GHZ sites. Conditional independence forces any perfectly shared outcome to be deterministic given the bit. This argument also applies to a joint refinement read out at each of the windows. Hence splitting can already have stopped while the label is still perfectly recorded. Conversely if "halting" means absence of all present nontrivial redundant labels, that follows by definition once all records disappear. Neither interpretation entails irreversible loss of the capacity to split. A later return to a recorded epoch can be included by changing the record column on that epoch.

## 4. Independent interference test with the same actual dynamics on the occupied subspace

Complete the states with a companion $\Xi_t$ using the same clock and spectator and an orthogonal record column. At zero take a single flipped record spin. During the recorded epoch use $R_-$. After $a$, choose either $G'$ or
$$
 B_*=(|0^r\rangle-|0010\ldots0\rangle)/\sqrt2 ,
$$
where the second string has a single one at the third site. Both strings have positive graph phase, so $B_*\perp G$. Its first site is certainly zero. The hidden choice $G'$ and the visible choice $B_*$ can be scheduled separately at every step.

The $2P$ states are orthonormal by construction. Make the one-step unitary shift each list around its own cycle, acting as identity on the complement. At time one the two projected branches, after normalization, are $(\Psi_1\pm\Xi_1)/\sqrt2$. Dephasing gives the equal mixture of $\Psi_1,\Xi_1$, and hence the dephased state later is the equal mixture of $\Psi_t,\Xi_t$. During the recorded epoch this mixture is indistinguishable from the actual state on any one window. The same is true after erasure whenever the companion uses $G'$, even on every pair of windows. In the $B_*$ case the probability of zero at the first record site is $1/2$ uninterrupted and $3/4$ dephased. Thus a local measurement sees a gap $1/4$. Choosing the first visible time to be any $c\ge a$ within the epoch, or omitting it, gives the claim. The actual states and their clock are identical for all these choices.

The difference is in how the dynamics acts on the orthogonal companion, which is absent from the uninterrupted input. The experiment directly tests what is lost by making the earlier alternatives incoherent. It does not identify recoherence with an increase in the overlap of complete branch vectors.

## 5. Time-independent realization and long continuous plateaus

For odd $P$, take the Fourier logarithm of each cycle with spectrum $2\pi k/P$ for $-(P-1)/2\le k\le(P-1)/2$, choosing the sign of the Fourier transform to give the specified shift at time one. Take zero on the orthogonal complement and units $\hbar=1$. This is a single time-independent Hamiltonian with norm below $\pi$, trace zero and initial energy expectation zero, equal to the infinite-temperature mean. Its action on the entire actual cycle is independent of the companion choice. No external clock or intermediate operations generate the prescribed evolution.

At real time $s$ the squared modulus of the coefficient of $\Psi_j$ in the uninterrupted orbit is
$$
 \left|\frac{\sin\pi(s-j)}{P\sin(\pi(s-j)/P)}\right|^2 ,
$$
by a geometric sum, interpreted by continuity. The companion evolved from time one has the same weights. At circular distance $d>0$ this is at most $1/(4d^2)$. Outside distance $h\ge2$ the total weight is $O(1/h)$ uniformly in $P$ by summing the two tails. If $s$ lies at least $h$ inside a constant epoch away from zero and any transitions, the normalized projection onto that epoch is within $O(h^{-1/2})$ in trace distance of the evolving pure state. All superpositions supported in the positive-time epoch have the prescribed one- and two-window marginals, since the distinct clock terms vanish there. This applies separately to the companion. Therefore the conclusions above hold with arbitrarily small error throughout long intervals. In particular the $1/4$ signal is stable, and spurious almost-perfect balanced copies on product plateaus are excluded by Section 1.

Taking the period much larger than all transition times, themselves widely separated compared with $h$, gives equilibration for a fraction of time arbitrarily close to one before recurrence, and the same long-run fraction over periods. One may take $w$ and $r$ tending to infinity. Every fixed bounded-diameter test is then included eventually. A strict irreversible convergence requirement at fixed finite volume would be incompatible with a nonconstant closed finite-dimensional orbit by recurrence.

This proves non-implication under the stated unitary hypotheses. It leaves model-specific times in spatially local chaotic Hamiltonians to additional dynamical assumptions.
