# Monopole Casimir sum rule, elementary spinless bounds, and an unoptimized spherical-harmonic SDP formulation for de Sitter four-point functions

**Claim status:** Partial result for PC-10916 (the monopole Casimir sum rule, its elementary spinless consequences, and a formulated—but unsolved—spherical-harmonic SDP hierarchy).

## Headline results, prior work, and explicit limits

### Headline results (partial)

1. **Monopole Casimir sum rule and elementary spinless bounds:** For an identical real-weight Hermitian boundary scalar $\phi$ of weight $0<\delta<d/2$ on the future unit sphere $S^d$ in $\mathrm{dS}_{d+1}$ with a positive, $SO_0(d+1,1)$-covariant, permutation-symmetric distributional four-point function, the $SO(d+1)$-invariant monopole pair state $v = \phi(1)^2|0\rangle$ has normalized quadratic Casimir expectation value exactly $\int c\,d\mu = 4\delta(d-\delta)/3$ (Eq. (2)). Elementary Markov/positivity inequalities then yield explicit spinless ($J=0$) bounds—for example, in $d=3$ ($\mathrm{dS}_4$) at $\delta=1/4$, the principal-series weight fraction at $|\nu|\ge 3$ is at most $11/135$, a spectral gap $g=9/4$ above a unique vacuum bounds the kurtosis by $27/16$, kurtosis $3$ forces at least $7/27$ light nonvacuum weight, and a hand algebraic identity on the monopole and dipole modes bounds the monopole fraction $m/\langle(x^2+Y)^2\rangle$ by $(33/34)^2$.
2. **Formulated (unsolved) spherical-harmonic SDP hierarchy:** We formulate a compact spherical-harmonic moment SDP hierarchy on the normalized four-point distribution ball, prove compactness and convergence to the infinite crossing-positive four-point cone without imposing a spectral cutoff or truncating exchanged spin, and treat contact terms conservatively within the total distributional cone.

### Explicit limits (why this is a partial result)

- **Spinless ($J=0$) sector only for explicit bounds:** Every explicit numerical bound reported here follows from the single Casimir sum rule (2) together with elementary inequalities (plus one hand-constructed $2\times 2$ identity on the monopole and dipole modes) and constrains **only the $SO(d+1)$-invariant pair state $v = x^2|0\rangle$ (spinless $J=0$ representations)**. No explicit bounds are obtained on spectral weights with nonzero spin $J > 0$.
- **No level of the SDP hierarchy is solved or optimized:** The hierarchy is formulated and proved convergent, but **no numerical SDP optimization is performed at any level $L$**; the only verified certificate (`verify.py`) is the hand algebraic identity on the monopole and dipole modes.
- **Omitted two-point normalization variable in the hierarchy:** As formulated below, the level-$L$ SDP variables $M_{ijkl}$ represent four-point moments only and **omit the two-point function $p = \langle x^2 \rangle$** (and the joint positive-semidefinite coupling between two-point and four-point moments) that normalizes the kurtosis $m/p^2$ in the gap and light-weight bounds. Incorporating $p$ into a joint moment matrix would be needed to optimize kurtosis-normalized bounds inside the hierarchy.
- **Remaining work for a full solution of PC-10916:** Implementing and optimizing the hierarchy (augmented with the two-point block where needed) to obtain certified numerical bounds for $d = 3$ ($\mathrm{dS}_4$), including on spectral weights with spin $J > 0$.

### Prior work credited and what is new relative to it

- **Earlier form of the main sum rule (Bonifacio and Hinterbichler, `arXiv:1910.04767`, Eq. (2.48)):** In *Unitarization from Geometry* (`arXiv:1910.04767`, Eq. (2.48)), James Bonifacio and Kurt Hinterbichler already proved for real scalar Laplacian eigenfunctions $\psi_{a_1}$ with eigenvalue $\lambda_{a_1}$ on any closed Riemannian manifold of volume $V$ the identity
  $$\sum_{a\neq 0}(4\lambda_{a_1} - 3\lambda_a)\,g_{a_1 a_1 a}^2 + 4 V^{-1}\lambda_{a_1} = 0,$$
  where $g_{a_1 a_1 a} = \int \psi_{a_1}^2\psi_a$. Including the constant zero-mode $\psi_0 = V^{-1/2}$ ($\lambda_0 = 0$, $g_{a_1 a_1 0}^2 = V^{-1}$, so $\sum_{a\ge 0} g_{a_1 a_1 a}^2 = \int \psi_{a_1}^4$) and identifying $\lambda_{a_1} = \delta(d-\delta)$, Eq. (2.48) reads identically as our mean-Casimir identity $\int c\,d\mu = 4\delta(d-\delta)/3$.
- **Non-perturbative cosmological bootstrap context:** Spectral positivity and the $\mathrm{dS}_2$ numerical bootstrap benchmark are developed by **Matthijs Hogervorst, João Penedones, and Kamran Salehi Vaziri**, *Towards the non-perturbative cosmological bootstrap* (`arXiv:2107.13871`, JHEP 02 (2023) 162); broader context appears in Baumann et al. (`arXiv:2203.08121`) and Şengör and Skordis (`arXiv:2205.11550`).
- **What is new relative to Bonifacio and Hinterbichler Eq. (2.48):**
  1. Re-deriving the $4/3$ mean-Casimir identity directly from the non-compact $SO_0(d+1,1)$ boost Ward identity (1) and permutation symmetry for general crossing-positive distributional de Sitter boundary four-point functions on $S^d$—applying to the continuous scalar principal-series ($c=d^2/4+\nu^2$) and complementary-series ($c=\Delta(d-\Delta)$) unitary spectral measure $\mu$ without assuming a discrete closed-manifold Laplacian spectrum or weak coupling;
  2. Recording its elementary spinless ($J=0$) Markov/positivity bounds (tail, gap/kurtosis, light-weight) and the hand monopole–dipole dual identity;
  3. Formulating the compact spherical-harmonic moment SDP hierarchy on the normalized four-point ball and proving its compactness/convergence, tail control, and conservative contact-term treatment (subject to the explicit limitations stated above).

## Scope

Use radial directions $n$ on the future unit $S^d$, with probability area measure and $D=d+1$. Take an identical Hermitian late-time scalar of real weight $0<\delta<d/2$ in the invariant state. Use the full four-point distribution, including disconnected terms. The hypotheses used here are

1. smeared products of two fields on the vacuum have finite norm with continuous distributional pairings,
2. the full four-point function has permutation symmetry and scalar conformal covariance **as a distribution**,
3. the Hilbert representation and partial-wave positivity in the question apply to these products.

This framework applies to crossing-positive four-point distributional data without weak-coupling or large-$N$ approximations, provided a symmetry-preserving equal-time limit with these properties exists. Bounds on spectral weights refer to specified projections of that measure, avoiding dependence on conventions for three-point tensor normalization. Locality or existence of a bulk QFT for every feasible moment tuple is not claimed.

## A crossing functional with explicit spinless ($J=0$) bounds

Write $x=\phi(1)$, $y_i=\phi(n_i)$, and $Y=\sum_i y_i^2$. Moments are shorthand for distributional pairings against independent test slots, never pointwise products at coincident arguments. Put $a=d-\delta$, $m=\langle x^4\rangle>0$, and $p=\langle x^2\rangle$. A boost in direction $i$ acts, up to common sign, by the infinitesimal derivation
$$B_i\phi(f)=\phi(a n_i f-\nabla n_i\cdot\nabla f).$$
This follows by integration by parts using $\Delta n_i=-d n_i$. In particular $B_i x=a y_i$ and $\sum_i B_i y_i=-\delta x$. The invariant state annihilates the boost variation of $x^3 y_i$, summed over $i$. Permutation symmetry identifies the three placements and the direct and crossed pairings:
$$
 3a\langle x^2Y\rangle=\delta m,\qquad
 \langle x^2Y\rangle=\sum_i\|x y_i|0\rangle\|^2 . \tag{1}
$$
These are genuinely four-slot relations: covariance of a positive kernel on ordered pairs alone does not give the re-pairing equality.

Let $v=x^2|0\rangle$. It is a compact-rotation ($K=SO(d+1)$) singlet, so only spinless ($J=0$) representations contribute to it. On this $K$-singlet subspace, the scalar Casimir in the positive convention acts as $C=-\sum_i B_i^2$, since rotation generators annihilate $v$. On any spherical principal-series component of weight $d/2+i\nu$, the scalar action on a constant test function gives $c=d^2/4+\nu^2$; spherical complementary-series components have $c=\Delta(d-\Delta)$; the trivial representation has $c=0$. On the singlet, the quadratic form is a sum of squared boost norms, and the singlet projection vanishes on nonspherical ($J>0$) spinning sectors (in the compact induced model, $K=SO(d+1)$-fixed vectors correspond by evaluation at a point to $SO(d)$-fixed vectors in the inducing representation).

Take $\mu$ to be the scalar Casimir spectral measure in $v$, divided by $m$. It is a probability measure including any atoms. Differentiating the smooth test functions and using (1) yields
$$
 \int c\,d\mu=\frac1m\sum_i\|B_i v\|^2
 =\frac{4a^2}{m}\langle x^2Y\rangle
 =\frac{4\delta(d-\delta)}3=:b . \tag{2}
$$
Indeed $Cv=2a\delta v-2a^2Y|0\rangle$, giving the $SO_0(d+1,1)$ de Sitter boundary counterpart of Bonifacio and Hinterbichler's closed-manifold eigenfunction sum rule (`arXiv:1910.04767`, Eq. (2.48)) with the constant zero-mode included and $\lambda=\delta(d-\delta)$. In a partial-wave convention with pair intertwiner $T_{\Delta,0}$, the normalized weight is $m^{-1}\rho_0 \|T_{\Delta,0}(1\otimes1)\|^2$, with multiplicities contracted if present.

Elementary positivity / Markov inequalities applied to the single identity (2) give the following bounds on the **spinless ($J=0$) monopole pair spectrum**:

* The principal-series fraction at $|\nu|\ge U$ is at most $b/(d^2/4+U^2)$ (no gap hypothesis required).
* Assume the only invariant ($c=0$) component of $v$ is the vacuum (weight $p^2/m$). Then nonvacuum weight below a positive $g$ is at least $1-p^2/m-b/g$. In particular, if the scalar spectrum coupling to $v$ has gap $g>b$ above the vacuum, then
$$\frac{m}{p^2}\le\frac g{g-b}.$$
For extra invariant sectors, replace $p^2/m$ by their total weight. The proof uses $c\ge g$ on the remaining support.
* At $d=3,\ \delta=1/4$, one has $b=11/12$. The principal-series tail at $|\nu|\ge 3$ is at most $11/135$. With no nonvacuum spherical weight below $g=9/4$, the kurtosis $m/p^2$ is at most $27/16$. Conversely, kurtosis $m/p^2=3$ requires at least $7/27$ of the total pair norm in light nonvacuum weight below $9/4$ under the same unique-vacuum assumption. (Similarly at $d=2,\ \delta=1/5$, $b=12/25$, tail at $|\nu|\ge 2$ is at most $12/125$, no-light-exchange kurtosis ceiling is $25/13$, and kurtosis $3$ forces at least $14/75$ light nonvacuum weight.)

There is also a hand-constructed two-mode (monopole + dipole) semidefinite algebraic identity. Write $z=\langle x^2Y\rangle$, $t=\langle Y^2\rangle$, $r=\delta/(3a)$, and $S=\left(\begin{smallmatrix}m&z\\z&t\end{smallmatrix}\right)\succeq 0$. Then
$$m+2z+t-(1+r)^2m=(-r,1)S(-r,1)^T+2(1+r)(3az-\delta m)/(3a).$$
Thus at $d=3,\ \delta=1/4$ the monopole fraction $m/\langle(x^2+Y)^2\rangle$ is bounded by $(33/34)^2 = 1089/1156$ (and at $d=2,\ \delta=1/5$ by $729/784$). This is an exact hand certificate on the monopole and dipole modes alone—not the output of a numerical SDP solver—and uses an unconditional, directly smeared four-point normalization.

## A formulated (unsolved) higher-dimensional harmonic SDP hierarchy

We now formulate a compact spherical-harmonic moment hierarchy and prove its convergence on the normalized four-point ball. **Important limitations:** (i) no level $L$ of this hierarchy is numerically solved or optimized in this submission, and (ii) the variables $M_{ijkl}$ below encode four-point moments only and **omit the two-point function $p=\langle x^2\rangle$** that enters the normalization $m/p^2$ of the kurtosis and gap bounds above (to optimize kurtosis-normalized objectives within the hierarchy, one would need to extend the moment matrix to include the vacuum/two-point block $(1, \phi(e_i)\phi(e_j))$ jointly).

Use a real orthonormal spherical harmonic basis $e_i$ of degrees $\ell_i$ on $S^d$, including the constant mode. Set $X_i=\phi(e_i)$. Choose an integer $s$ and weights $w_i=(1+\ell_i)^{-s}$. Define the positive normalization scale
$$\mathcal N_s=\sum_{ij}w_iw_j\langle X_i X_j X_i X_j\rangle .$$
For every continuous four-point distribution, some sufficiently large $s$ makes $\mathcal N_s$ finite: on compact $S^d$ the distribution has finite order, harmonic derivatives have polynomial sup norms by Sobolev embedding, and the number of harmonics of degree $\ell$ grows polynomially in $\ell$. Positivity makes each summand nonnegative. Equations (1)–(2) are independent of $s$.

At level $L$:

1. Introduce real four-index variables $M_{ijkl}$ for all four degrees at most $L$, symmetric under **all** permutations of $(i,j,k,l)$. Impose matrix positivity $[M_{ijkl}]_{(ij),(kl)}\succeq 0$ and the ball normalization $\sum_{\ell_i,\ell_j\le L} w_iw_j M_{ijij}\le 1$ (using an inequality rather than equality avoids an unjustified truncation equality).
2. For each tuple whose four degrees are all at most $L-1$, impose the rotation and boost Ward identities: in each of the four slots replace the harmonic by its infinitesimal transform and set the sum to zero. Because tangential differentiation and multiplication by $n_i$ raise harmonic degree by at most $1$, every term stays within degree $\le L$. For rational $\delta$, all coefficients can be generated exactly in polynomial bases via $\langle n_1^{2k_1}\cdots n_D^{2k_D}\rangle=\prod_i(1/2)_{k_i}/(D/2)_{\sum_i k_i}$ (odd powers vanish) and algebraic Gram orthonormalization. These define finite SDPs.
3. Maximize any finite harmonic four-point linear functional over the level-$L$ feasible set. A certified finite dual identity would provide a rigorous upper bound (floating-point optima alone are not certificates). For a positive optimum on the unrestricted ball, homogeneity identifies the $L\to\infty$ limit with the sharp ratio to $\mathcal N_s$ in this crossing-positive four-point cone; using the negative objective yields lower bounds under the same ball convention.

**Convergence proof.** Restrictions of level-$(L+1)$ feasible arrays are level-$L$ feasible. By the $2\times 2$ principal minors of $[M_{ijkl}]_{(ij),(kl)}\succeq 0$ and the ball normalization, every entry lies in the compact interval
$$ |M_{ijkl}|\le (w_iw_jw_kw_l)^{-1/2} . $$
By compactness (diagonal subsequence of level maximizers), there exists an infinite array satisfying all Ward equations, all finite positivity minors, and the full normalization $\sum_{i,j} w_iw_j M_{ijij}\le 1$ by monotone summation. Its polynomial growth defines a continuous distribution on $(S^d)^4$ via rapid decay of spherical-harmonic coefficients of smooth test functions. Symmetry, positivity, and Ward equations extend by density and continuity, and the infinitesimal Ward identities integrate to $SO_0(d+1,1)$ invariance by differentiating along one-parameter orbits of smooth tests. Conversely, every normalized crossing-positive four-point distribution restricts feasibly to every level $L$. Thus the decreasing sequence of level-$L$ optima converges to the supremum on the infinite crossing-positive four-point ball. Smooth objectives follow by adding the explicit tail majorant $\sum_{\max\ell>L}|f_{ijkl}|(w_iw_jw_kw_l)^{-1/2}$ and sending $L\to\infty$. These are necessary four-point conditions; no claim of completion to higher $n$-point correlators is made.

## Why this formulation retains the full unitary spectrum (including spin $J>0$)

For a smooth pair test $f$ on $S^d\times S^d$, complete the test space modulo zero-norm elements in the positive Gram form $M(\overline f,f)$. Invariance gives a strongly continuous unitary diagonal $SO_0(d+1,1)$ representation. The test-to-vector map is continuous by the distribution bound, so smooth tests map to smooth vectors. Under the unitary direct-integral decomposition of $SO_0(d+1,1)$, the diagonal matrix element is the integral of squared norms across all spins $J\ge 0$, principal-series parameters $\nu$, complementary/discrete series, and atoms. For any two smooth pair tests $f,g$, the total absolute integral of their cross term is at most $\sqrt{M(\bar f,f)M(\bar g,g)}$ by Cauchy–Schwarz. Smooth four-slot tests therefore have absolutely convergent sums of separated harmonic pairings by the entry majorant above, justifying re-pairing, integrated projections, and finite derivative tests without pointwise interchange at singular cross-ratio loci.

For explicit spectral tail control on finite harmonic pair tests of degrees $\ell,\ell'$, the maximal compact $SO(d+1)$ types lie in the tensor product of degrees $\ell$ and $\ell'$. Any principal-series spin $J$ contributing must occur upon restriction of one of these compact types to $SO(d)$ by the induced-representation construction; in particular, symmetric-traceless spin satisfies $J\le \ell+\ell'$. For this finite set of spins, the principal-series Casimir is $c=d^2/4+\nu^2-J(J+d-2)$ in the sign convention of (2). For any positive integer $k$, integrating $|c|^{2k}$ against the squared-norm measure equals $\|C^k f\|_M^2$ with $C$ acting jointly in the two test slots. Above a cutoff where $d^2/4+U^2-\max J(J+d-2)>0$, dividing that finite moment by the $2k$-th power of this lower bound controls the large-$|\nu|$ tail while retaining all positive spinning contributions implicitly. However, as emphasized in the limitations above, **extracting explicit numerical bounds on spinning ($J>0$) spectral weights requires actually solving the hierarchy at levels $L\ge 2$**, which has not been done here.

## Contact terms and diagnostic checks

No unsigned finite part of a divergent conformal-block integral is used. The input must admit a positive covariant distributional extension including contact terms. If the scaling degree transverse to every partial collision stratum (treated inductively from smaller clusters) is strictly less than its codimension, the extension preserving that scaling degree is unique there (any difference supported on the stratum has at least the scaling degree of a transverse delta distribution). Otherwise, all contact ambiguities compatible with positivity, Ward identities, crossing, and normalization are retained inside the variables for the **total** distribution; optimizing over this larger cone is conservative, and every spectral statement refers to its actual positive Hilbert measure. Anomalous Ward identities, noncommuting contact prescriptions, or fields lacking such distributional boundary products fall outside this framework.

The script `verify.py` checks only the exact rational algebra for the Casimir sum rule (and its match with Bonifacio–Hinterbichler Eq. (2.48)), the elementary spinless bounds, the hand monopole/dipole dual identity, and a truncated rotation-invariant Gram matrix saturating that 2-mode bound at $d=3,\delta=1/4$ and $d=2,\delta=1/5$. That truncated matrix is only a feasibility test for the 2-mode identity; no existence of an interacting saturating theory is inferred.
