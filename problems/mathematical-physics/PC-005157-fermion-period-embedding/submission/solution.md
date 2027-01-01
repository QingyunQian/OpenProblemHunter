# PC-5157 · Exact exponentially local Floquet embedding with a fermionic gain and loss margin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rigorous transient effective-Liouvillian bounds for driven dissipative quantum lattice systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

**Full solution**

The period average has a direct volume-independent local bound through t=o(T^(-1/(2d+1))) on polynomial-growth lattices. For the specified finite-range fermion dynamics with strictly positive averaged gain and loss, a uniformly local one-particle logarithm and noise inversion give exact stroboscopic evolution on the full observable algebra at small T.

Locality in the exact theorem is CAR locality, including a parity convention for odd probes. The correction between periods can be signed. The general comparison assumes locally Markovian pieces, bounded range and polynomial growth. No optimality is asserted for that comparison.

## Direct comparison on ordinary spin lattices

Take uniformly bounded local strength in adjoint operator norm, finite range, and ball volumes at most $C(1+R)^d$. First suppose each local term is Markovian. Use the period average. For a norm-one probe of fixed support $S$, restrict both evolutions to the radius $R$ neighborhood. The local Markovian Lieb–Robinson truncation estimate [Barthel and Kliesch] bounds the sum of restriction errors by $C_S e^{ct-aR}$ for some $a,c>0$ (absorb the polynomial shell factor by decreasing $a$). The estimate uses only contraction and locality. For clarity, if $K_X$ kills identity, differentiate $K_X U(t,s)^\dagger A$ backwards in $s$, separating generator terms disjoint from $X$ whose propagator commutes with $K_X$ and contracts. Iteration bounds the normalized norm by paths of overlapping terms from $X$ to $S$ with ordered time integrals. The first sum of strengths costs $C|X|$, subsequent ones cost a constant since ranges are bounded. A path of length $l$ reaches at most $l$ ranges. Exponential weighting and summing $C^l t^l/l!$ give the estimate after a Duhamel integral over crossing terms at the restriction boundary.

On this ball each generator has norm at most $M=C_S(1+R)^d$. The two integral expansions through first order coincide over a period. Each remainder is at most $M^2 T^2/2$ by contraction in the remaining integral. Telescope at $t=nT$ to get
$$
C_S e^{ct-aR}+M^2 tT.
$$
Take $aR\ge ct+2\log(1/T)$ with bounded rounding. This proves the stated window. For a partial period one adds at most $2MT$ using identity micromotion. More generally even for a signed local decomposition into identity-annihilating adjoints with globally contractive Markov evolution, the average works for a logarithmic window. The following details avoid assuming Markovian restricted generators.

For any local probe of support size $k$ the time-ordered series on a short slice of length $s$ has order-$j$ norm sum at most $(Js)^j\prod_{i<j}(k+bi)/j!$ times its norm, where $b$ bounds term sizes. One can instead use contractivity of the full evolution to localize by the following commutator estimate. For a norm-one single-site unitary $U_i$ let $\delta_i(A)=\sup_{U_i}\|[U_i,A]\|$. Commuting the probe commutator through the full equation leaves terms $[\operatorname{ad}U_i,L_X^\dagger]A$ only at $X\ni i$. Subtracting the Haar average over $X$ bounds each by $4\|L_X^\dagger\|\sum_{j\in X}\delta_j(A)$. The integral inequality gives an exponential bound $C_S e^{ct}$ for the sum of $\delta_i$ weighted by $e^{a\,dist(i,S)}$, by bounded range and strength. Hence full evolved probes admit ball approximations by Haar averaging with error $C_S e^{ct-aR}$. In the telescoping sum localize the input to each one-period difference this way. Its remainder is $O_S(T^2(1+R)^{2d})$ by the same first two local norm sums with full contractions. Take $aR=ct+3\log(1/T)$ with rounding. In fact this recovers the polynomial window too.

## An exact positive class

Use finitely many fermionic modes per site and the canonical anticommutation relations (CAR). Set $\hbar=1$. Take number-preserving quadratic Hamiltonian matrix $h=h^*$ and loss and gain matrices $D,G\ge0$. In Lindblad convention $L\rho L^*-\{L^*L,\rho\}/2$ use jumps
$$
P\,l^* c,\qquad P\, c^* g,\qquad D=\sum ll^*,\quad G=\sum gg^* ,
$$
where $P$ is total parity and $c$ a column of annihilators. This parity convention agrees on even observables with ordinary linear jumps. On an odd observable it compensates the sign of moving a disjoint linear jump past it. Thus each bilinear superoperator coefficient acts locally in CAR support, kills disjoint probes and enlarges support by at most its two indices. This is a fermionic locality statement, with no claim that an odd fermion is a local spin under a string encoding.

Suppose the matrices are finite range with bounded row and column sums of absolute entries and
$\overline G,\overline D\ge\eta I$ for fixed $\eta>0$. No instantaneous gap is required. Define
$$
K=-ih-(D+G)/2,\quad \dot X=K X,\quad
\dot Y=K Y+Y K^*+G,\qquad (X,Y)(0)=(I,0).
$$
Then $C_{ij}=\langle c_j^* c_i\rangle$ evolves to $XCX^*+Y$. This pair determines the **whole** map even on non-Gaussian states. Here is a verification. Use normal products $c_{j_1}^*\cdots c_{j_q}^* c_{i_p}\cdots c_{i_1}$. The derivative acts by $K$ on each $i$ index and $\bar K$ on each $j$ index, plus for every pair $(a,b)$ the product with those indices removed times $(-1)^{a+b}G_{i_a j_b}$. Indeed the sandwich term has sign $(-1)^{p+q}$ from parity. Moving each linear factor across the product cancels the no-contraction terms against the anticommutator. A single contraction gives the half-loss or half-gain drift on that index. Normal ordering the remaining gain factor across an opposite index gives the two half contributions to the pair term, with the sign of moving both indices to position one. Loss is already normally ordered. Equivalently this follows by applying the graded product rule for anticommutation, $\{c_i,c_j^*\}=\delta_{ij}$. Solving the triangular equations replaces each unpaired leg by $X$ or $\bar X$ and sums over subsets of paired legs with the corresponding minors of $Y$ and deletion signs (for subsets $I,J$ the sign is $(-1)^{\sum I+\sum J}$). Differentiating the minors gives precisely the displayed deletion rule. These products span the matrix algebra.

## Local logarithm and inverse noise integral

Use the maximum of exponentially distance-weighted row and column norms with fixed exponent $\mu>0$. It is submultiplicative and adjoint invariant. All following estimates are in it, uniformly in volume. At one period
$$
X=I+T\bar K+O(T^2),\qquad Y=T\bar G+O(T^2)
$$
by the integral equations. Hence $B=T^{-1}\log X=\bar K+O(T)$ by the convergent series. Define
$$
\mathcal M(Z)=T^{-1}\int_0^T e^{sB} Z e^{sB^*}\,ds,\quad
G_e=\mathcal M^{-1}(Y/T),\quad D_e=-B-B^*-G_e,\quad
h_e=i(B-B^*)/2.
$$
The map differs from identity by at most $e^{2T\|B\|}-1$, so the Neumann inverse preserves Hermiticity. The two rates differ from their averages by $O(T)$ also in spectral norm by the row-column bound. They are positive for small $T$ depending only on the uniform bounds and margin. This proves global complete positivity and trace preservation. Expanding the dissipator in matrix entries gives exponentially summable two-index interactions. Individual entries need not be Lindblad generators.

The effective pair agrees exactly at $T$, hence at all integer periods and for every fixed probe. For $0\le s<T$ compose the exact partial map with the inverse static map at $s$ on the right. The inverse uses the same polynomial moment formulas with pair $(X_e^{-1},-X_e^{-1}Y_e X_e^{-*})$, as follows by composing affine pairs or running the ODE backwards. Periodically extend this correction. It interpolates exactly. Its entries have uniform exponential bounds with drift near identity and noise $O(T)$. For any fixed-degree product the finite minor expansion bounds terms leaving radius $R$ by $C_S e^{-\mu R}$ using one weighted row per outgoing leg. This proves local micromotion on all fixed supports without requiring positivity of the inverse.

## Prior work on this problem

[DTitovAI #268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [DTitovAI #4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766) and [fykuang02 #13916](https://github.com/OpenRSI-Foundation/physics-commons/issues/13916) give much stronger signed estimates, damping estimates, a Lindblad obstruction and a high-order positive drive class. The independent contribution here is exact positive embedding with spatial decay from one-particle data at fixed local noise margin, without a waveform or a long-time truncation.

## Sources

[Official statement for PC-5157](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

- [arXiv 1508.05797](https://arxiv.org/abs/1508.05797)
- [arXiv 1809.11121](https://arxiv.org/abs/1809.11121)
- [Local Markov evolution](https://arxiv.org/abs/1111.4210)
- [Quasi-free Lindblad dynamics](https://iopscience.iop.org/article/10.1088/1742-5468/ac8e5c)
