# PC-8852 · Perfect contact spheres as a corollary of Titov's theorem and an alternative multiplicity proof

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A uniform bound for the number of simple orbits of perfect Reeb flows](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

**Corollary and alternative proof · partial contribution**

For $n\ge3$ the bound $2n-3$ follows from Denis Titov's theorem in [#1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866). I show explicitly why rational perfection implies its filtered rank-one hypothesis. Section 2 gives an alternative proof of the multiplicity step by averaging over Smith dilates of an arbitrary regular interval. The finiteness argument and numerical consequence are Titov's.

I withdraw the claim of a new full solution. The alternative estimate controls all positive regular mod-two sublevel ranks by the same constant as the resulting bound on action multiplicity.

Denis Titov's [PC-6266, #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866) and [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) already cover every form in PC-8852, including the dimension bound. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15577#issuecomment-8245930622) pointed out the implication from perfection to the hypothesis of that theorem.

## 1. Two counts

Let $\alpha=f\alpha_0$ be as in the problem. Its strict realization as a star-shaped hypersurface is $z\mapsto\sqrt{f(z)}z$. Denote the enclosed domain by $W$. Use the disk trivialization, write $d=n-1$, and count each iterate once. A *prime* is a simple orbit. An alternating prime has just its odd iterates good, while a non-alternating prime has every iterate good. Nondegeneracy includes all iterates. In particular the closed orbits in any bounded period range form a finite list up to time shift, by the positive lower bound for periods and compactness followed by transverse isolation at the limiting iterate.

Here are the rational facts we use. Perfection gives exactly one good orbit in each Conley–Zehnder index $n+1,n+3,\ldots$ and none elsewhere. Indeed the sphere's linearized homology has rank one in degrees $2n-2,2n,\ldots$ with grading shift $n-3$, and the differential vanishes. The actions of these generators are strictly increasing in this ordering and $\Delta/A$ is constant, where $\Delta$ is the mean index and $A$ the action. These are the ordering and resonance results of Gürel, §3.1 and Theorem 1.2. They do not require finitely many primes. In the ordering argument the shift between successive one-dimensional degrees is carried by a strict drop in action. The equality of ratios extends to all iterates by homogeneity. The ratio is positive since $|\mu-\Delta|\le d$ and prime indices are at least $n+1$.

### 1.1. Why Titov's theorem applies directly

Use ordinary rational symplectic homology in the filling grading. Below the first positive period it is one-dimensional in degree $n$. At each isolated positive action the local window splits over the orbits. A bad iterate contributes zero over $\mathbb Q$, a good orbit of index $\mu$ contributes one copy of $\mathbb Q$ in each of $\mu,\mu+1$. These are the inputs in [Titov, §1](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) and [Çıneli, Ginzburg and Gürel, §2.2.3](https://arxiv.org/abs/2606.13372). A value supporting only bad orbits leaves all rational groups unchanged.

Induct on good actions in Gürel's strict order. Just before index $\mu=n+1+2j$, $j\ge0$, the only class has degree $\mu-1$. At this crossing the window-to-sublevel connecting map in that degree is
$$
 \mathbb Q=SH^{\rm win}_{\mu}\longrightarrow SH^{-}_{\mu-1}=\mathbb Q .
$$
It is onto. Otherwise the old class injects through the crossing by exactness. At every later crossing the window has zero degree-$\mu$ part, because all later good indices are at least $\mu+2$. Thus this class would survive in the direct limit, contradicting $SH(W;\mathbb Q)=0$ for the displaceable domain. The connecting map is therefore an isomorphism. Exactness leaves precisely the upper window generator in degree $\mu+1$, as required for the next step. Ties with bad actions change nothing.

This proves $\dim_{\mathbb Q} SH^t(W;\mathbb Q)=1$ at every positive regular cut, which suffices for #1866. At a spectral value either one-sided convention gives rank one as well. Consequently Titov's result already proves finiteness and gives, with the finite-orbit theorem cited there, exactly $n$ non-alternating primes and at most $n-3$ alternating ones. In particular there are three primes for $n=3$. This completes the deduction of the answer. The remainder records the alternative multiplicity estimate and explains its place in Titov's argument.

### 1.2. Counts for the alternative estimate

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

## 2. An alternative proof of Titov’s multiplicity step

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

## 3. Titov’s Fourier argument for finitely many classes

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

## 4. The dimension bound already deduced in #1866

For clarity, all the bad iterates also satisfy dynamical convexity. For a prime $z$, the elementary index iteration bound is
$$
 \mu(z^k)\ge k\mu(z)-(k-1)d\ge 2k+d\ge n+1 .
$$
For example, in the strongly nondegenerate index formula (third reference, §2), the linear term iterates exactly and each of at most $d$ irrational rotation terms contributes a difference $2\lfloor k\theta\rfloor-2k\lfloor\theta\rfloor+1-k\ge1-k$. Thus we have a nondegenerate, dynamically convex star-shaped boundary with finitely many prime closed orbits. Theorem A of the third reference now gives exactly $n$ non-alternating primes and at most $n-3$ alternating primes. This proves the claimed bound, with equality for $n=3$. The finite-orbit input here is Titov’s argument with the alternative §2 estimate.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008852/)

Denis Titov's [PC-6266 submission #1866](https://github.com/OpenRSI-Foundation/physics-commons/issues/1866), [proof §§3–5](https://github.com/DTitovAI/physics-commons-research/blob/8c7d5f3492a539769f27439165c0919176895dc4/pc-6266-reeb-periods/proof.md) covers the shared finiteness mechanism for the rank-one problem.

[Gürel, Perfect Reeb flows and action-index relations](https://arxiv.org/pdf/1401.2665), Theorem 1.2, Corollary 1.6 and §3.1, for the rational action ordering and the non-alternating bound.

[Çıneli, Ginzburg and Gürel, Closed Orbits of Dynamically Convex Reeb Flows](https://arxiv.org/pdf/2410.13093), §§2.3–2.5 and 3.1, especially Theorems 2.3 and 2.5, (2.8)–(2.9), (2.18)–(2.21) and the characteristic-two discussion before Theorem 2.16.

[Çıneli, Ginzburg and Gürel, On the Hofer–Zehnder conjecture for Reeb flows without symmetry](https://arxiv.org/pdf/2611.17542), Theorem A, Corollary B and §2.
