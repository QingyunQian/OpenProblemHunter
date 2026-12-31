# PC-8852 · Perfect contact spheres have finitely many simple orbits and at most 2n − 3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A uniform bound for the number of simple orbits of perfect Reeb flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

**Full solution**

Yes. One can take $B(n)=2n-3$ for every $n\ge3$, with exactly three simple orbits when $n=3$. Gürel's ordering supplies bounded discrepancy under perfection. A Smith dilation estimate on filtered ranks gives bounded multiplicity, after which Titov's Fourier obstruction from PC-6266 gives finiteness. The numerical bound then follows from Çıneli, Ginzburg and Gürel.

The argument includes bad iterates when counting multiplicities at a common period. It uses rational perfection only for the good orbit data. Sharpness of the upper bound in higher dimensions is not asserted.

## Attribution and scope

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) already gives the rational-class strategy, the common-period estimate and the Fourier obstruction used in §3 below for a different hypothesis, filtered rank one. Here the good count follows from rational perfection by Gürel. Section 2 bounds every filtered mod-two rank by averaging on Smith-dilated intervals, as an alternative to Titov's displacement average over multiples of one period. The dimension bound uses the later finite-orbit theorem.

## 1. Two counts

Let $\alpha=f\alpha_0$ be as in the problem. Its strict realization as a star-shaped hypersurface is $z\mapsto\sqrt{f(z)}z$. Denote the enclosed domain by $W$. Use the disk trivialization, write $d=n-1$, and count each iterate once. A *prime* is a simple orbit. An alternating prime has just its odd iterates good, while a non-alternating prime has every iterate good. Nondegeneracy includes all iterates. In particular the closed orbits in any bounded period range form a finite list up to time shift, by the positive lower bound for periods and compactness followed by transverse isolation at the limiting iterate.

Here are the rational facts we use. Perfection gives exactly one good orbit in each Conley–Zehnder index $n+1,n+3,\ldots$ and none elsewhere. Indeed the sphere's linearized homology has rank one in degrees $2n-2,2n,\ldots$ with grading shift $n-3$, and the differential vanishes. The actions of these generators are strictly increasing in this ordering and $\Delta/A$ is constant, where $\Delta$ is the mean index and $A$ the action. These are the ordering and resonance results of Gürel, §3.1 and Theorem 1.2. They do not require finitely many primes. In the ordering argument the shift between successive one-dimensional degrees is carried by a strict drop in action. The equality of ratios extends to all iterates by homogeneity. The ratio is positive since $|\mu-\Delta|\le d$ and prime indices are at least $n+1$.

Rescale actions by this common ratio divided by two, so the new action $x$ equals $\Delta/2$. All windows and bar lengths below use this same linear change of units. If $x_j$ is the $j$th good action, starting with $j=1$, the index estimate gives
$$
 j\le x_j\le j+d,\qquad
 N(t)=\#\{j:x_j\le t\},\qquad |N(t)-t|\le n\quad(t\ge0).                 \tag{1}
$$
For the count $M(t)$ of **all** closed orbits, including bad iterates and counting coincidences with multiplicity,
$$
 M(t)\le 2N(t)\le 2t .                                                 \tag{2}
$$
Indeed among the first $l$ iterates of any prime at least half are good. This estimate is cumulative. A bound in every short interval for the good count alone does not give such a bound for the full count.

## 2. Each rational period class is finite

We give the details since the possibility of unbounded multiplicity of bad actions is consequential here. Put
$$
 D(t)=\dim SH^t(W;\mathbb F_2)
$$
for the **ordinary**, action-filtered symplectic homology, summing over degrees. We use the following inputs from the second reference.

* $W$ is a displaceable star-shaped domain with vanishing total symplectic homology. There is a uniform finite bound on bar lengths (Theorem 2.3). In particular for a fixed $C$ strictly larger than this bound, the map from filtration $t-C$ to $t$ vanishes for $t>C$.
* Smith's inequality (Theorem 2.5) gives $D(2t)\ge D(t)$.
* The relative group across an isolated action value is the direct sum over its orbits, by (2.18)–(2.20). Each nondegenerate orbit contributes rank two over $\mathbb F_2$, including a bad iterate. Locally one has the homology of the orbit circle with the orientation twist trivial in characteristic two, as in §2.4 and the discussion before Theorem 2.16. This statement uses no assumption of perfection over $\mathbb F_2$.

We can ignore endpoints lying in the action spectrum in integrals. By the vanishing map, the exact sequence injects the group at $t$ into the relative group across the last $C$ units. Splitting that window at its finitely many action values, or using (2.21), yields for almost all $t>C$
$$
 D(t)\le 2\big(M(t)-M(t-C)\big).                                     \tag{3}
$$
Consequently for $C<u<v$,
$$
 \int_u^v D(t)\,dt\le 2C\,[M(v)-M(u-C)]\le 4Cv.                        \tag{4}
$$
The first inequality charges each orbit at most $2C$.

To use (4), take **any** open positive interval $(a,b)$ disjoint from the spectrum, with $0<a<b<\infty$. Write $D_0$ for its constant rank. Smith dilation gives $D(t)\ge D_0$ almost everywhere on $(2^k a,2^k b)$, for every $k$. The rough bound (4) alone would depend on the relative width of the interval. We need a width-independent estimate. In fact there is a constant $c\le2$ such that
$$
 M(t)=ct+o(t).
$$
To prove it, let $a_i$ run through the rescaled prime actions. From (2) applied to any finite collection and then letting $t\to\infty$,
$\sum_i 1/a_i\le2$. Now $M(t)=\sum_i\lfloor t/a_i\rfloor$, so dominated convergence gives the assertion with $c=\sum_i 1/a_i$. Apply the **first** bound of (4) and let $k\to\infty$ with $a,b$ fixed:
$$
 D_0\le\lim_{k\to\infty}
 \frac{2C[M(2^k b)-M(2^k a-C)]}{2^k(b-a)}=2Cc .
$$
Thus the rank on both sides of any positive action is uniformly bounded. At an action shared by $h$ orbits the relative rank is $2h$. The exact sequence bounds it by the sum of the two adjacent ranks, whence $h\le2Cc$.

Group the primes by rational ratios of their actions. Every finite subset of one such class has a common positive multiple of its actions. The iterates at this multiple are distinct, so the preceding uniform bound applies to the cardinality of **every** such subset. Each class is therefore finite.

## 3. There are only finitely many classes

There are at most $n$ non-alternating primes by Gürel, Corollary 1.6. One can also see this directly from (1). In any finite selection of non-alternating primes, simultaneous approximation gives a multiple of the first action arbitrarily close to multiples of every other action. Take the multiple large enough that all are positive. These are distinct good generators. A cluster of $l$ such actions has span at least $l-1-d$ by (1), giving $l\le n$.

It remains to bound the number of classes consisting entirely of alternating primes. In each such class choose its largest prime action $b$, which exists by §2 and is unique by strict ordering. Associate the positive frequency
$$
 \xi=\frac{1}{2b}.
$$
The bounded function $F(t)=N(t)-t$ has at this frequency a Fourier mean of absolute value $1/(2\pi)$. To check this, write $e(u)=\exp(2\pi i u)$. Integration by parts gives
$$
 2\pi i\xi\,\frac1T\int_0^T F(t)e(-\xi t)\,dt
 =\frac1T\sum_{x_j\le T} e(-\xi x_j)+o(1),
$$
since the boundary term and the integral of the pure exponential divided by $T$ tend to zero. For an individual prime the normalized sum is bounded by $1/a_i$. We may thus take its limit prime by prime by the summability proved in §2. For a non-alternating prime it vanishes unless $a_i\xi$ is integral. For an alternating prime the progression is $a_i,3a_i,5a_i,\ldots$ and the limit vanishes unless $2a_i\xi$ is integral, by geometric summation. Either resonance would place the prime in the chosen rational class. Inside that class $a_i/b$ is in $(0,1]$, so only $b$ contributes. Its phases are all $-1$ and its density is $1/(2b)$. The right hand side tends to $-\xi$, proving the claim.

Distinct classes supply distinct frequencies. For any finite selection of $l$ of them the exponentials are asymptotically orthonormal on $[0,T]$ with measure $dt/T$. Subtract their linear combination with coefficients equal to the Fourier means just computed from $F$ and expand its nonnegative mean square. This gives
$$
 \frac{l}{4\pi^2}\le \liminf_{T\to\infty}\frac1T\int_0^T |F(t)|^2\,dt
 \le n^2 .
$$
Hence only finitely many classes occur. By §2 this proves finiteness of the simple orbits. The order of these two steps matters. The progressions of odd multiples of $b,2b,4b,\ldots$ would together give every multiple of $b$, and that hypothetical infinite class has no largest action.

## 4. Dimension-only bound

For clarity, all the bad iterates also satisfy dynamical convexity. For a prime $z$, the elementary index iteration bound is
$$
 \mu(z^k)\ge k\mu(z)-(k-1)d\ge 2k+d\ge n+1 .
$$
For example, in the strongly nondegenerate index formula (third reference, §2), the linear term iterates exactly and each of at most $d$ irrational rotation terms contributes a difference $2\lfloor k\theta\rfloor-2k\lfloor\theta\rfloor+1-k\ge1-k$. Thus we have a nondegenerate, dynamically convex star-shaped boundary with finitely many prime closed orbits. Theorem A of the third reference now gives exactly $n$ non-alternating primes and at most $n-3$ alternating primes. This proves the claimed bound, with equality for $n=3$. The finite-orbit hypothesis of that theorem has been proved independently above.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) covers the shared finiteness mechanism for the rank-one problem.

[Gürel, Perfect Reeb flows and action-index relations](https://arxiv.org/pdf/1401.2665), Theorem 1.2, Corollary 1.6 and §3.1, for the rational action ordering and the non-alternating bound.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5 and 3.1, especially Theorems 2.3 and 2.5, (2.8)–(2.9), (2.18)–(2.21) and the characteristic-two discussion before Theorem 2.16.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Theorem A, Corollary B and §2.

## Previous submissions

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) already gives the rational-class strategy, the common-period estimate and the Fourier obstruction used in the submitted §3 for a different hypothesis, filtered rank one. Here the good count follows from rational perfection by Gürel. Section 2 bounds every filtered mod-two rank by averaging on Smith-dilated intervals, as an alternative to Titov's displacement average over multiples of one period. The dimension bound uses the later finite-orbit theorem.
