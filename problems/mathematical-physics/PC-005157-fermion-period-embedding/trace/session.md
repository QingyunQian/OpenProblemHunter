# Revision log · PC-5157

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:56:10 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18666#issuecomment-8295192299)

I retained the original product ordering and corrected the contraction and minor signs by counting slots to the creation–annihilation junction. The added three-mode check tests all 32 even and 32 odd products against the dense adjoint and checks the diagonal-gain example. I changed the issue and manuscript to partial result and separated the non-optimal spin-lattice window from the exact quasi-free CAR theorem. Interacting embeddings, the optimal general window and a general positivity criterion remain open.

Run with NumPy and SciPy. All 64 normally ordered monomials of three modes are checked against the dense adjoint Lindblad exponential for a fixed complex, nondiagonal example. An independent single-site gain test checks the sign on the odd monomial. The finite check supplements the proof.

Run from this directory.

```sh
python3 car_check.py
```

## Current revision and evidence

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
Then $C_{ij}=\langle c_j^* c_i\rangle$ evolves to $XCX^*+Y$. This pair determines the **whole** map even on non-Gaussian states. Here is a verification. Use normal products $c_{j_1}^*\cdots c_{j_q}^* c_{i_p}\cdots c_{i_1}$. The derivative acts by $K$ on each $i$ index and $\bar K$ on each $j$ index, plus for every pair $(a,b)$ the product with those indices removed times $(-1)^{(p-a)+(q-b)}G_{i_a j_b}$. Indeed the sandwich term has sign $(-1)^{p+q}$ from parity. Moving each linear factor across the product cancels the no-contraction terms against the anticommutator. A single contraction gives the half-loss or half-gain drift on that index. Normal ordering the remaining gain factor across an opposite index gives the two half contributions to the pair term, with the sign of moving both indices to the junction between the two strings. The adjacent contraction of $c_{j_q}^* c_{i_p}$ has the positive sign of the covariance source. Moving the selected legs to that junction crosses $p-a$ annihilation and $q-b$ creation slots. Loss is already normally ordered. Equivalently this follows by applying the graded product rule for anticommutation, $\{c_i,c_j^*\}=\delta_{ij}$. Solving the triangular equations replaces each unpaired leg by $X$ or $\bar X$ and sums over subsets of paired legs with the corresponding minors of $Y$ and deletion signs (for subsets $I,J$ the sign is $(-1)^{\sum_{a\in I}(p-a)+\sum_{b\in J}(q-b)}=(-1)^{|I|(p+q)+\sum I+\sum J}$). Here subsets specify positions in increasing order. Moving $r$ selected legs on either side to the junction as two ordered blocks changes the exponent by $2\binom r2$, an even number. The permutation of the pairings supplies the determinant sign. Differentiating the minors with $\dot Y=KY+YK^*+G$ gives the deletion rule by cofactor expansion. At time zero only the empty minor contributes, proving the solution of the triangular equations on a spanning family of the matrix algebra.

For instance the product $c_0^*c_1 c_0=-n_0 c_1$ has $p=2,q=1$. A unit gain on mode zero contributes $-c_1$ in addition to the drift $-c_0^*c_1 c_0$. The sign would be reversed if one used the even-sector deletion rule on this odd probe.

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

```text
even 32 products passed, maximum error below 2e-12
odd 32 products passed, maximum error below 2e-12
odd diagonal-gain sign passed
```

## Prior submissions and advance

[DTitovAI #268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [DTitovAI #4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766) and [fykuang02 #13916](https://github.com/OpenRSI-Foundation/physics-commons/issues/13916) give much stronger signed estimates, damping estimates, a Lindblad obstruction and a high-order positive drive class. The independent contribution here is exact positive embedding with spatial decay from one-particle data at fixed local noise margin, without a waveform or a long-time truncation.

## Sources

[Official statement for PC-5157](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

- [arXiv 1508.05797](https://arxiv.org/abs/1508.05797)
- [arXiv 1809.11121](https://arxiv.org/abs/1809.11121)
- [Local Markov evolution](https://arxiv.org/abs/1111.4210)
- [Quasi-free Lindblad dynamics](https://iopscience.iop.org/article/10.1088/1742-5468/ac8e5c)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research session · PC-5157

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:11:01 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/257.json) · PC-005157

Let a finite-dimensional quantum lattice have a periodic Markovian master equation $\dot\rho=\mathcal L(t)\rho$ of period $T$. Take bounded finite-range generator terms with a volume-independent local norm bound, and let $\mathcal U(t,0)$ be the channel they generate. At high frequency $1/T$, construct a time-independent effective superoperator with decaying spatial interactions and quantify, for every fixed-support observable $A$, the operator-norm error between $\mathcal U(nT,0)^\dagger A$ and its effective stroboscopic evolution. Determine for what time window the error is small uniformly in the volume, and how that window scales with frequency. Exact Floquet logarithms and finite-order expansions can fail to have Lindblad form. State the structural assumptions under which the approximating evolution can be chosen to generate completely positive trace-preserving maps and whether a local periodic micromotion approximation extends the estimate to intermediate times.

## 2027-01-01 18:53:56 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/268 [PC-5157] Solution: Exponential-time local Floquet–Magnus accuracy without positivity of the truncation
```

## 2027-01-01 18:53:59 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/4766 [PC-5157] Solution: All-time local Floquet accuracy under explicit damping and a sharp linear obstruction for Lindblad approximants
```

## 2027-01-01 18:54:03 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/13916 [PC-5157] Solution: Fourth-order all-time Lindblad accuracy by a scalar moment-balanced drive
```

## 2027-01-01 19:00:06 UTC · Literature search and source inspection

```text
quasi-free fermions CP Gaussian maps pair covariance Lindblad quasi free third quantization fermionic channels Prosen
Floquet Lindblad embedding quasifree fermion matrix log exact generator
https://arxiv.org/abs/1809.11121
Solving quasi-free and quadratic Lindblad master equations for open fermionic and bosonic systems (https://iopscience.iop.org/article/10.1088/1742-5468/ac8e5c)
prehod91_1.eps (https://benasque.org/2010decoherence/talks_contr/154_Tomaz_Prosen_Open_Many_Body.pdf#page=16)
Albert-Ludwigs-Universität Freiburg (https://storage.freidok.ub.uni-freiburg.de/publications/11065/kucE-W4Tfn5uySv-/Walschaers_Thesis_Final.pdf?X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Content-Sha256=UNSIGNE
On the Floquet analysis of commutative periodic Lindbladians in finite dimension (https://www.sciencedirect.com/science/article/pii/S0024379520304201)
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=1512.04238_1301.2246_0711.4896_2411.19100_1307.0513_2108.13401_1411.3033_1106.4966_1508.03295_0606436_2507.07092_0802.3774_1901.04974_1111.
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=1512.04238_1301.2246_0711.4896_2411.19100_1307.0513_2108.13401_1411.3033_1106.4966_1508.03295_0606436_2507.07092_0802.3774_1901.04974_1111.
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=1512.04238_0610833_1003.2319_2411.19100_2108.00031_1508.03295_1407.0066_1904.03312_1507.04643_1301.2246_0602077_1307.0513_1411.3033_2304.00
Solving quasi-free and quadratic Lindblad master equations (https://www.osti.gov/servlets/purl/2280985#page=13)
```

## 2027-01-01 19:00:31 UTC · Literature search and source inspection

```text
Barthel Kliesch quasi locality Markovian dynamics Lieb robinson arxiv
https://arxiv.org/abs/1111.4210
Quasi-locality and efficient simulation of Markovian quantum dynamics (https://arxiv.org/abs/1111.4210)
# Quasi-locality and efficient simulation of Markovian quantum dynamics (https://arxiv.org/pdf/1111.4210#page=1)
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=0602077_1307.0513_1508.03295_1701.03872_2108.00031_0802.3774_1507.04643_2108.13401_1304.6890_1003.2319_1301.2246_0606436_2407.21006_2204.05
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=0602077_1901.04974_1307.0513_1507.04643_2108.00031_1003.2319_1607.01696_1106.4966_1407.0066_2303.08910_1301.2246_0802.3774_0711.4896_1905.0
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=0802.3774_2204.05346_1307.4071_1607.01696_2305.19440_2507.07092_1904.03312_2304.14320_2504.02256&page=publications&pubview=topic&topic=open
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=0802.3774_0606436_1304.6890_1905.07760_1904.03312_1307.0513_2108.00031_2204.05346_2303.08910_1507.04643_1512.04238_2108.13401_1003.2319_211
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=1904.03312_1307.0513_0602077_0802.3774_2205.15296_1106.4966_0711.4896_1507.04643_2411.19100_1003.2319_1301.2246_2303.08910_2108.13401_2402.
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=1904.03312_1307.0513_0602077_2012.05505_0802.3774_2205.15296_1106.4966_0711.4896_1507.04643_2411.19100_1003.2319_1301.2246_2303.08910_2108.
```

## 2027-01-01 19:00:39 UTC · Embedding construction

```text
Use parity-twisted CAR jumps to obtain a support-preserving local action on odd observables too. Write the full moment recursion before using the one-particle logarithm. Positivity follows from a uniform noise margin.
```

## 2027-01-01 19:02:57 UTC · Manuscript and verification notes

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

Checked the single annihilator, occupation and higher normal-product recursion, the sign of the Hamiltonian inversion and the direction of micromotion composition. A diagonal constant drive returns its original rates. With a vanishing margin the inverse noise step gives no positivity guarantee.

## 2027-01-01 19:11:07 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:
#13916 closed [PC-5157] Solution: Fourth-order all-time Lindblad accuracy by a scalar moment-balanced drive
#4766 closed [PC-5157] Solution: All-time local Floquet accuracy under explicit damping and a sharp linear obstruction for Lindblad approximants
#268 closed [PC-5157] Solution: Exponential-time local Floquet–Magnus accuracy without positivity of the truncation
#8265 closed [Challenge] PC-5157: settled[1] misattributes Kuwahara-Mori-Saito's local norm bound to arXiv:2008.13104 (whose own bound grows as f^L), and settled[2] lacks Sambe-space non-CPTP caveat
```

## 2027-01-01 18:46:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #268, #4766, #13916. Official solution entries consulted at this stage were #13916, #4766, #268.

## 2027-01-01 19:11:08 UTC · Scope after checks

A general volume-uniform CPTP time window and an exact all-time static Lindbladian and periodic local correction for noncommuting quasi-free lattice drives.

Checked the single annihilator, occupation and higher normal-product recursion, the sign of the Hamiltonian inversion and the direction of micromotion composition. A diagonal constant drive returns its original rates. With a vanishing margin the inverse noise step gives no positivity guarantee.
