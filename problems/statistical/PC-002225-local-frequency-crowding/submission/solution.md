# PC-2225 · Macroscopic equilibration from sparse local resonances with a sharp interacting-chain test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Implication from microscopic thermalization to macroscopic thermalization in isolated quantum systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/)

**Full solution**

I give a local frequency criterion for general short-range Hamiltonians and an equivalence for bounded-degree commuting interactions. When nonzero transition frequencies are shared by only subextensively many local densities, concentration for most times is equivalent to subquadratic initial variance of the conserved projections. A fixed-window cat preparation in an interacting Ising chain shows a sharp resonance threshold even with microscopic equilibrium at every time.

The criterion uses microscopic equilibration for the mean. The example has an initially nonequilibrium macroscopic distribution, with locally thermal reduced states. Sparse local frequencies are a sufficient structural hypothesis, not a necessary property of all thermalizing systems.

## A local test without a global gap-counting assumption

Write one observable as $A=V^{-1}\sum_i a_i$ with at most $cV$ Hermitian terms, support diameter at most $\ell$, norm at most one after fixed rescaling. Positive volume fractions allow this normalization. Let $\mu$ be its microcanonical mean, $D_i$ a bounded conserved part and $b_i=a_i-D_i$. Use $D=V^{-1}\sum_iD_i$. For the exact dynamics suppose
$$
V^{-2}\sum_{ij}\left\|\frac1{T_V}\int_0^{T_V}b_i(t)b_j(t)\,dt\right\|=o(1),\quad
\langle(D-\mu)^2\rangle_0=o(1).
$$
Only one test duration $T_V$ is needed per volume. The first test is local when the evolution admits uniform local approximants up to that time. For norm errors $\epsilon_V$ and bounded terms the substitution costs $O(\epsilon_V)$ by the product inequality. In particular it can be done on neighborhoods larger than the Lieb–Robinson distance by a logarithmic buffer on fixed-dimensional lattices with uniform finite-range norms.

Indeed the time-window average of $(A(t)-D)^2$ has norm bounded by the first expression. Every translated window obeys the same bound by conjugation. The long-time mean of its expectation therefore tends to zero. The triangle inequality for the norm of $(A(t)-\mu)\psi_0$ in time-averaged squared norm gives sufficiency and necessity of the second test under the first. The same works with upper long-time means. The microscopic hypothesis yields
$\overline{|\langle A(t)\rangle-\mu|}=o(1)$
by trace duality **uniformly over the summands**. The first test then forces $|\langle D\rangle_0-\mu|=o(1)$ by Cauchy–Schwarz, so only $\operatorname{Var}_0 D$ needs checking. This is where local equilibration removes the unknown conserved bias.

Bounded outcomes give equivalence of vanishing mean square with concentration at every fixed tolerance for most times. One direction uses Markov twice, first on outcomes then times. The other splits the bounded square into good and bad outcomes and times. For the fixed commuting family take a union bound, or use the marginals for necessity.

## An exactly local resonance test

Let $H$ be a sum of mutually commuting, bounded-range, bounded-degree terms, with bounded site dimensions. Each $a_i(t)$ is exactly its evolution under the sum of terms meeting its support, because all remaining exponentials cancel. Resolve this finite matrix to write
$$
a_i(t)=D_i+\sum_{\omega\in\Omega_i}e^{i\omega t}B_{i\omega}
$$
with $\Omega_i$ nonzero signed frequencies, $D_i$ the constant part. All blocks are local, $\|B_{i\omega}\|\le1$ by time averaging, and the number per term is uniformly bounded by $s$. The projection commutes with the full $H$. Put $n_\omega=\#\{i:\omega\in\Omega_i\}$. The long-time pair test costs at most $V^{-2}\sum n_\omega^2$ since only opposite frequencies survive. Hence $\max n_\omega=o(V)$ suffices as $\sum n_\omega\le scV$. These checks involve no many-body diagonalization. Arbitrarily small nonzero frequency differences are allowed for the long-time question. At finite test time a nonresonant pair contributes at most $\min(1,2/(T_V|\omega+\nu|))$ per block pair. Initial summable covariances of the $D_i$ give the second test, but large correlations of the original $a_i$ are allowed.

## Sharp preparation with genuine spin interactions

On a periodic chain of length $V$ a multiple of fixed $b>\ell+3$, let
$$
H=\sum_i h_i Z_i+J\sum_i Z_iZ_{i+1},\qquad
J>0,\quad 3J<h_i<4J,\qquad A=V^{-1}\sum X_i .
$$
Use a central energy shell $|E|\le V^{2/3}$. At infinite temperature the energy variance is $O(V)$ by Pauli orthogonality. Hence the shell's fractional rank tends to one and its uniform state tends in trace norm to the maximally mixed state. The equilibrium mean of $A$ is zero.

For each residue class modulo $b$ take the equal pure superposition of all-$+X$ and all-$-X$ product vectors on that class. Tensor the $b$ cats. Its reduced state on any region containing at most one site per class is maximally mixed. The energy second moment is $O(V)$ since distinct bounded $Z$ strings in $H^2$ have vanishing expectation except identity products (a nonempty set of at most four flips cannot flip a whole class at large volume). Project onto the shell and normalize. This changes all bounded expectations by $o(1)$ uniformly in time by the small lost weight. Even before projection every diameter-$\ell$ block stays maximally mixed, since its evolved operators involve only one extra neighbor on each side. The local hypothesis thus holds. But $\langle A^2\rangle_0\to1/b$, so the initial measurement distribution is macroscopically nonequilibrium.

The local flip frequencies are $\pm 2(h_i+u)$ for $u=0,\pm2J$. There is no constant component. Distinct fields have disjoint frequency sets by their restricted range. Thus if the largest field multiplicity is $o(V)$ the macroscopic measurement equilibrates.

Conversely suppose along a subsequence some field occurs at least $\epsilon V$ times. Work first before projection. Conditional on a cat branch, each site's one-point function is its branch sign times $\cos(2h_it)\cos^2(2Jt)$ by averaging the two neighbor spins in the $Z$ basis. For any term of $A(t)^2$ the support cannot connect distinct branches at large volume. Thus its total expectation equals that of the incoherent mixture. Jensen in each branch bounds this below by
$$
\sum_{r=1}^b\left[V^{-1}\!\sum_{i\equiv r}\cos(2h_it)\cos^2(2Jt)\right]^2 .
$$
All cosine coefficients inside each square are nonnegative. The repeated field supplies its central frequency with coefficient at least half its relative multiplicity in that class. Time orthogonality and Cauchy give a lower bound $\epsilon^2/(8b)$ after averaging. Projection costs only $o(1)$. Hence subextensive maximum multiplicity is **exactly** the threshold for this preparation. The obstruction lives in coherent long-distance correlations invisible to every tested microscopic region.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002225/)

- [Thermalization framework](https://arxiv.org/abs/1712.08790)
- [Isolated-system example](https://arxiv.org/abs/2310.18880)

## Prior work on this problem

Compare [#271](https://github.com/OpenRSI-Foundation/physics-commons/issues/271), [#6028](https://github.com/OpenRSI-Foundation/physics-commons/issues/6028) and the [#1501 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/1512) on transport examples, and [#4716](https://github.com/OpenRSI-Foundation/physics-commons/issues/4716) on preparation bandwidth. I use local transition overlap and an initial conserved variance test. Neither transport nor a preparation gap is assumed.
