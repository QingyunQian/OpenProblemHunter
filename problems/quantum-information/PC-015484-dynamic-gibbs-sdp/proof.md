# Reusing Gibbs expectation tests across noncommuting SDP updates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-015484

**Theorem.** With the normalization, bounded-radius promises, sparse access and quantum-read classical-write memory (QCRAM) of [van Apeldoorn and Gilyén, Sections 1.1–1.2](https://arxiv.org/pdf/1804.05058), an additive $\epsilon$ SDP solver uses

$$
\widetilde O\!\left(s(\sqrt n+\sqrt m)\Gamma^4\right),
\qquad \Gamma=\max(1,Rr/\epsilon),
$$

queries and elementary operations for constant success probability. The algorithm tracks the expectation tests used by MMW. It applies to arbitrary Hermitian input matrices satisfying the promises. The time for the thermal part improves from $\widetilde O(s\sqrt n\,\Gamma^5)$ to $\widetilde O(s\sqrt n\,\Gamma^4)$. The $\sqrt m$ term keeps its fourth power. For instance the improvement saves a factor of order $\Gamma$ up to logarithms when $m=O(n)$. This is a bound for optimization, with no claim of improved cost to export an unrestricted fresh Gibbs sample on demand.

The input has $\|A_j\|,\|C\|\le1$, $A_1=I$, $b_1=R>0$, primal feasibility, and an optimal nonnegative dual $y^*$ with $\sum_j y^*_j A_j\succeq C$ and $\|y^*\|_1\le r$, $r\ge1$, with common optimal value OPT. The sparse oracles supply row locations and entries, including controlled inverse access, and there is coherent access to the right sides. We count two-qubit gates, input queries, QCRAM operations and classical processing with polylogarithmic word lengths. Tildes absorb polylogarithms in the input parameters, including the usual numerical bit costs. We charge explicitly for routing quantum registers.

The idea is to store a **binary partition of the elapsed updates**. For a short interval the change in every expectation can be estimated from relatively inaccurate thermal measurements along a longer interpolation segment. We save batches of purified samples at those interpolation points. A threshold search extracts only one bit at a time and restores all batches after each bit. The restoration check can exploit the product structure even when the state being checked is entangled. This last cost matters because checking by undoing every preparation would erase the improvement.

## 1. The interface to optimization

Write $A_0=-C$, $b_0=-h$ for a trial objective $h$. Pad every matrix by one zero to get $B_j=A_j\oplus 0$ on $N=n+1$ dimensions. Set
$$
K=\max(1,16R(r+1)/\epsilon),\quad \tau=1/K,\quad
\eta=\tau/8,\quad T=\lceil64K^2\log(2N)\rceil.
$$
We round $K$ up to a power of two before setting $\tau,\eta,T$. Thus $\tau\le\epsilon/(16R(r+1))$. At the start of round $t$, with zero-based indexing,
$$
H_t=\eta\sum_{u<t} B_{j_u},\qquad
\rho_t=\frac{e^{-H_t}}{\operatorname{Tr}e^{-H_t}},\qquad
v_j(t)=\operatorname{Tr}(B_j\rho_t)-b_j/R .
$$
The task is to return a $j_t$ with $v_{j_t}(t)\ge\tau$, or certify $\max_j v_j(t)\le 2\tau$ and stop. Either outcome is allowed in the overlap.

On stopping, $X=R(\rho_t)_{[n],[n]}$ satisfies every inequality, including the objective inequality, to $2R\tau$. It is a scalar times the Gibbs state of the unpadded sum, specified by the update list. Explicitly, for $n_j(t)=|\{u<t:j_u=j\}|$, output $y'_0=\eta n_0(t)$ and $y'_j=\eta n_j(t)$ for $j\ge1$ with the convention that the Gibbs exponent is $-\sum_{j\ge1}y'_j A_j+y'_0 C$. The scalar $z$ is $R$ times the probability of the physical subspace. Estimate it once to $R\tau$ by $\widetilde O(K^2)$ fresh preparations and measurements, clipping to $[0,R]$. The reported primal then has errors at most $3R\tau$.

If all $T$ steps are taken, let $p$ be the empirical frequencies of the selected constraints, including index zero. The usual matrix regret inequality is
$$
\frac1T\sum_{t<T}\operatorname{Tr}(\rho_t B_{j_t})
\le\lambda_{\min}\Big(\sum_j p_j B_j\Big)
+\frac{\log N}{\eta T}+\eta.
$$
Indeed Golden–Thompson and $e^{-\eta B}\preceq I-\eta B+\eta^2 I$ give a one-step log partition function increase bounded by $-\eta\operatorname{Tr}(\rho_t B_{j_t})+\eta^2$. Use the largest exponential eigenvalue as a lower bound at the endpoint. The last two terms sum to at most $\tau/4$. Thus with $c=-p\cdot b/R$, the dummy coordinate gives $c\ge3\tau/4$, and $\sum_j p_j A_j+cI\succeq(3\tau/4)I$. In particular $p_0>0$. Otherwise taking a trace against a feasible $X$ gives a nonpositive upper bound on a strictly positive quantity if $X\ne0$. If $X=0$ is feasible and $p_0=0$, then $c\le0$ directly. Equivalently, one can use the padded feasible state of trace one in the regret inequality. Consequently
$$
y_j=(p_j+c\,\mathbf 1_{j=1})/p_0,\quad j\ge1
$$
is dual feasible with value $h$. These rational computations can use exact counts and the original finite input words (for fixed-point data). With more general binary rational words one may round $c$ upwards within $p_0\epsilon/(16R)$, using a lower bound $p_0\ge1/T$ and interval arithmetic. This adds at most $\epsilon/16$ to the value.

For the standard solver with threshold $g$, run at $h=g-\epsilon/2$ and $h=g+\epsilon/2$. At the lower threshold the stopping case gives the requested primal, and the other case rules out an exact primal reaching $g$. At the upper threshold the dual case gives the requested dual. A stopping case there rules out any exact dual of value at most $g$, since a primal returned at trial $h$ implies
$$
\mathrm{OPT}\ge h-3(1+r)R\tau\ge h-3\epsilon/16
$$
by the bound on $y^*$. The lower-threshold outcome also distinguishes the two promised value cases. Binary search on $[-R,R]$ with overlapping errors gives an additive value estimate if desired. One can amplify a value estimate by medians. For certificate outputs with high confidence, one can repeat the capped procedure below until a run terminates without a time abort, increasing internal accuracies by logarithmic factors.

## 2. Data stored for the moving state

For a Hermitian $F$ and contractions $D=D^\dagger,B=B^\dagger$, put
$$
f(z)=\operatorname{Tr}(B e^{-F-zD})/\operatorname{Tr} e^{-F-zD}.
$$
It is analytic on a neighborhood of $|z|\le1/2$ and bounded there by $5$, uniformly in $F$ and dimension. In the ordered exponential expansion, the coefficient of $z^q$ in the numerator is, up to sign, the integral of
$\operatorname{Tr}(B e^{-a_0F}D e^{-a_1F}\cdots D e^{-a_qF})$
over the simplex $a_i\ge0,\ \sum a_i=1$ of integration volume $1/q!$ in $q$ coordinates. This expansion follows by iterating the variation-of-constants formula. Schatten Hölder with exponents $1/a_i$ and infinity for the contractions bounds the integrand by $Z=\operatorname{Tr}e^{-F}$. The same applies to the denominator. It stays within $(e^{1/2}-1)Z$ of $Z$, proving the assertion without commuting factors.

Use $p$ first-kind Chebyshev nodes $z_k=(1+\cos\theta_k)/8$, $\theta_k=(k+1/2)\pi/p$, $0\le k<p$, in $[0,1/4]$. The cardinal polynomials are
$$
l_k(z)=1/p+(2/p)\sum_{a=1}^{p-1}\cos(a\theta_k)T_a(8z-1),
$$
by discrete cosine orthogonality. Thus $\sum_k|l_k|\le 2p$ on the interval. Using $|T_a'|\le a^2$ there in the rescaled variable, one gets
$$
\sum_k |l_k(d)-l_k(0)|\le16p^3 d,\qquad 0\le d\le1/4.
$$
Taylor truncation at degree $p-1$ has error at most $10\cdot 2^{-p}$ there by Cauchy's estimate. Interpolation reproduces that truncation. Therefore
$$
\left|f(d)-f(0)-\sum_k[l_k(d)-l_k(0)]f(z_k)\right|
\le20(1+2p)2^{-p}. \tag{1}
$$

Use epochs of $K$ rounds. At an epoch boundary save purified copies of the anchor state. Within the epoch, partition the completed prefix into aligned dyadic intervals of decreasing lengths according to the binary digits of the prefix length. Append a singleton and merge equal adjacent lengths as for binary addition. A newly formed interval $[a,a+\ell)$ uses
$$
F=H_a,\quad D=\ell^{-1}\sum_{a\le u<a+\ell} B_{j_u},\quad d=\eta\ell.
$$
Store batches of purified Gibbs states for $F+z_kD$ for this interval. Its contribution to the current expectation of $B_j$ is (1) with $B=B_j$. Adding the anchor and the active increments telescopes to $\operatorname{Tr}(B_j\rho_t)$ within the sum of interpolation errors. Discard batches for merged intervals. All stored preparations refer only to immutable portions of the past list. No information about future updates is needed.

Here and below "copies" denote separate pure output registers of identical deterministic preparation circuits for each batch, retaining their purifying registers. For a test accuracy $e=1/(K\,\mathrm{polylog}(2m))$ specified in Section 3, choose $p=O(\log(2Km))$ so that the sum of (1) over at most $q=1+\log_2 K$ intervals is below $e/8$. Estimate the anchor mean within $e/8$, and node means for length $\ell$ within
$$
u_\ell=\min\{1,e/(128q p^3\eta\ell)\}.
$$
The derivative bound makes total node measurement error at most $e/8$. Allow the remaining slack for preparation bias and arithmetic. The resulting coherent estimate for each fixed $j$ on the stored product has error at most $e$ with failure probability at most $\xi$, where $\log(1/\xi)$ is polylogarithmic. Indeed measure a bounded expectation estimator (Section 5) on independent copies, reversibly compute averages and combine the estimates. Concentration follows by Hoeffding and a union bound over the active batches, since the output probabilities of this circuit agree with those for measured samples. Take biases less than one fourth of the indicated individual tolerances, and concentrate to half those tolerances. All coefficients can be computed to inverse-polynomial error with polylogarithmic word lengths.

This costs $\widetilde O(K^2)$ copies per anchor and $\widetilde O(\ell^2)$ per interval, counting all its nodes. At most $\widetilde O(K^2)$ copies are active at once. Across $T$ rounds, at most $T/\ell$ intervals of length $\ell$ are created. Hence the total number of stored copies ever initialized is
$$
\widetilde O\left((1+T/K)K^2+\sum_{\ell=1,2,4,\ldots,K}(T/\ell)\ell^2\right)
=\widetilde O(TK).
$$
This count requires being able to reuse the current product after each search. The following sections justify that step and account separately for all further calls to preparation circuits.

## 3. Binary tests and restoration

Let $D_m=\lceil\log_2(m+1)\rceil$, $w=\tau/(D_m+1)$ and $e=w/4$. On a subset of $b\le m+1$ indices test whether some violation is at least $a$, against all violations being at most $a-w$. Compare each coherent estimate with $a-w/2$. Let $P_j$ be its accepting projector pulled back by the circuit, on the stored product with common clean scratch. Write the initial unit vector there as $\psi$. In the first case some $\|P_j\psi\|^2\ge1-\xi$, and in the second all are at most $\xi$.

Here is the needed fast OR argument, included to specify its output and workspace. Add an index uniform over the subset, with isometry $V$ adjoining it, and use the projectors $VV^\dagger$ and $P=\sum_j |j\rangle\langle j|\otimes P_j$. For an eigenvector of $Q=V^\dagger P V=b^{-1}\sum_jP_j$ of eigenvalue $\lambda=\sin^2\theta$, Grover iterations between these projectors starting in its image under $V$ give success $\sin^2((2u+1)\theta)$ after $u$ iterations. This follows by resolving that image along its normalized $P$ and $I-P$ components. These planes are mutually orthogonal for an orthonormal eigenbasis, with the endpoint cases immediate. Thus probabilities average over the spectral measure of $Q$ in $\psi$.

Use $u=0$ with probability one half and otherwise $u$ uniform on $0,\ldots,M-1$ with $M=\lceil 32\sqrt b\rceil$. For $\lambda\ge 1/(16b)$ success is at least $1/8$. For $\lambda\ge1/2$ use the zero-iteration branch. Otherwise the random branch averages to
$1/2-\sin(4M\theta)/(4M\sin(2\theta))$.
For all $\lambda$ success is at most $4M^2\lambda$. In the first promise case, the low spectral projector $E$ of $Q$ below $1/(16b)$ satisfies $\|EP_j\|\le1/4$ by $P_j\preceq b Q$. Hence $\|E\psi\|\le1/4+\sqrt{\xi}$, giving total success above $1/10$ for sufficiently small $\xi$. In the second case it is at most $4M^2\xi$, below $1/100$ for, say, $\xi=10^{-9}/(m+1)$. A random choice of iteration count is classical. For each fixed choice the entire operation is a binary projective measurement $P'$ pulled back through a unitary, obtained by computing, measuring one flag and undoing. Any uniform-index preparation is also undone.

**Recovery.** Use the alternating projections of [Farhi et al., pp. 7–8](https://arxiv.org/pdf/0912.3823), with one initial measurement. Record that first bit. Measure the rank-one projector $S$ onto the initial product including all clean workspace. If this fails, alternate $P'$ and $S$ until $S$ succeeds, ignoring subsequent $P'$ outcomes. Let $p'$ be the initial probability of $P'$. For $0<p'<1$ the motion is confined to the span of $P'\psi'$ and $(I-P')\psi'$, where $\psi'$ includes all zero ancillas. Immediately after any failed $S$ measurement the vector is the unique orthogonal direction in this plane up to phase. The probability of first failure is $2p'(1-p')$, exactly the probability of returning on each subsequent pair of measurements given failure. Thus the **unconditional** expected number of $S$ tests is two, and it is one at the endpoints. No lower bound on $p'$ or its complement is needed. The successful return is exact in this ideal analysis.

After restoration the next binary trial has the original input even conditionally on the previous bit. Repeat to distinguish the two probability ranges by an empirical cutoff $1/20$ with error below $1/(1000T(D_m+1))$, using logarithmically many trials. Test the full set starting at $a=2\tau$. A negative result permits stopping. A positive result guarantees a member of value at least $a-w$. Then at each split test just the left half at the current guaranteed lower bound. On a positive result keep it and subtract $w$ from the bound. On a negative result the right half retains the bound. After at most $D_m$ splits the remaining member has value at least $\tau$. The implications hold outside the union of promise-test errors, even when a call falls in its indifference interval.

The important distinction is that the bit is read **before** restoration. The algorithm uses the unconditional expected cost with a global time cap. A bound conditional on every possible transcript need not hold.

## 4. Implementing the product projector

For $k$ copies of the same pure preparation $U|0\rangle$ of polylogarithmic width, let $G$ be the gate and query cost of $U$. We implement a coherent binary flag for any factor outside its target line, to inverse-polynomial isometry error, in
$$
\widetilde O(k^{7/6}+\sqrt k\,G). \tag{2}
$$
This is an approximate nondemolition measurement of the two complementary spaces. Measuring individual factors would generally destroy the superpositions needed on failure.

To see this, at a leaf use $U^\dagger$, test for zero coherently, and reapply $U$. The ideal flag is diagonal in the joint decomposition by the commuting good and bad projectors on the factors. Pad to a cube of side $b=\lceil k^{1/3}\rceil$ with trivial good positions. Equivalently one may initialize the extra copies, multiplying the batch size by at most eight. At each of three levels a node has $b$ children. Given ideal coherent flags for the children, evaluate their OR coherently by the randomized Grover calculation of Section 3 with the random choices in superposition, including independent repetitions and a reversible OR of the trial outcomes. For a fixed string of child flags there is zero false acceptance and constant success per trial if any flag is set. Copy the computed bit and invert the computation. On input with the scratch clean this approximates a clean XOR flag within twice the square root of the failure probability in vector norm. This holds also for a target bit in superposition. Since the procedure preserves each orthogonal pattern subspace, the bound holds in operator norm on the clean-input subspace, including entangled inputs. In particular it does not leak a witness position.

There are $\widetilde O(\sqrt b)$ child calls at each node. To act on the selected child coherently, route that group of registers to a fixed port by index-controlled swaps, use the same child circuit there, and undo the route. At a node containing $x$ leaves, routing and un-routing cost $\widetilde O(x)$ per child call. All children use the same preparation. The recurrence for a clean flag, including its inverse constructed by the same compute-copy-uncompute rule, is
$$
C(x)\le \widetilde O(\sqrt b)(C(x/b)+x),\qquad C(1)=\widetilde O(G+1).
$$
With three levels the routing sum is $\widetilde O(b^{7/2}+b^3+b^{5/2})$ and the leaf cost $\widetilde O(b^{3/2}G)$, giving (2). Replacing ideal subcalls by approximate ones is justified by telescoping with the ideal prefix. Each ideal flag leaves its designated scratch clean, including in the reversed computation, and the approximate clean XOR circuits may be taken self-inverse. There are polynomially many subcalls so choosing sufficiently small inverse-polynomial errors at each level suffices. The three levels use only polylogarithmic amplification factors. Sequential Grover steps reuse the scratch. The uniform-index registers and repeated trial work at a fixed level require only polylogarithmic ancillary width beyond the child workspace, since the chosen iteration count can control a fixed loop of gates.

Apply these flags separately to the polylogarithmically many homogeneous batches, compute the joint OR together with a nonzero test of all search scratch, copy the result, and undo the flags. This implements $S$ versus $I-S$ with the stipulated accuracy. The scratch involved in the search has size $\widetilde O(K^2)$ by reusing the same individual test workspace through the Grover iterations. In particular the inverse of a test uses the same space. The scratch test itself costs $\widetilde O(K^2)$. Using $k\le\widetilde O(K^2)$ and $G=\widetilde O(s\sqrt N K)$ gives per restoration check
$$
\widetilde O(K^{7/3}+s\sqrt N K^2). \tag{3}
$$
No unit-cost indexed swap on a bank of quantum states has been assumed.

## 5. Uniform implementation of the primitives

These details give a width and preprocessing justification for the usual Gibbs cost in this application. In particular we need to be able to apply the inverse of the *same* preparation after a search. A block encoding below means a unitary whose compression onto a fixed zero-ancilla subspace equals the specified matrix to sufficient precision.

By [van Apeldoorn and Gilyén, Lemma 11](https://arxiv.org/pdf/1804.05058), sparse access implements a block encoding of $B_j/s$ in polylogarithmic work with a constant number of queries. Padding with the dummy coordinate can be done by a zero block. For $H=H_a+zD$ at a stored point, $H/\Lambda_0$ has such an encoding for $\Lambda_0=s(1+\eta T)=\widetilde O(sK)$. Prepare a linear combination of the two uniform selections from the prefix and interval with weights proportional to $\eta a,z$, using a zero block for slack. Read the selected past index via QCRAM, apply its block encoding, undo the read and unprepare the selection. The same holds at the anchor. Uniform superpositions on finite intervals use successive binary splits by the fractions of valid leaves, in polylogarithmic work.

We detail elementary polynomial filters to avoid assuming cost-free generation of long signal-processing phase sequences. For a Hermitian compression $L$ of a unitary $U$, replace $U$ by the Hermitian unitary
$\begin{pmatrix}0&U\\U^\dagger&0\end{pmatrix}$
with the extra qubit compressed on $|+\rangle$. Calling this involution $W$ and the compression projector $\Pi$, the compression of $[(2\Pi-I)W]^a$ is $T_a(L)$. Indeed an eigenvector of $L$ lifted into $\Pi$ and its image under $W$ span the plane of a rotation of angle $\arccos\lambda$ up to sign. Consequently a polynomial in this basis of degree $d$ and coefficient one-norm $J$ can be encoded divided by $J$ or any larger normalizer, in $\widetilde O(d+1)$ work and polylogarithmic quantum width. Select powers with amplitudes proportional to square roots of absolute coefficients, add their signs, and use a loop up to $d$ controlled on the selected exponent. Slack uses a zero compression. Explicit binary tree state preparation by controlled rotations costs $\widetilde O(d+1)$ and uses polylogarithmic width.

Here are the functions used for those polynomials. Write $\nu$ for an arbitrarily small inverse-polynomial accuracy and take $h_0=\lceil 2\log(10/\nu)\rceil$.
* For the observable, use $F(x)=sx/(1+(sx/2)^{2h_0})$ on $[-1,1]$. On $|x|\le1/s$ the discrepancy from $sx$ is at most $\nu$.
* For the sampler, given $0\preceq H'\preceq\Lambda I$, with $\Lambda\ge1$, use
$$
F(x)=\frac{e^{-\Lambda x/2}}{1+e^{-h_0(\Lambda x+1)}}.
$$
On $[0,1]$ it is within $\nu$ of $e^{-\Lambda x/2}$.

For each filter, $F(\cos\theta)$ has bounded absolute value in a complex strip of width $c/(h_0 A)$ about the real axis, for an absolute sufficiently small $c>0$, where $A=s$ or $\Lambda$ respectively. Indeed the imaginary part of $A\cos\theta$ is at most $2c/h_0$ there. For the first function write $u=s\cos\theta/2$. For $|u|\le1/2$ the denominator is bounded away from zero. Otherwise the argument of $u$ is within $O(c/h_0)$ of $0$ or $\pi$ modulo $2\pi$, so $|1+u^{2h_0}|$ is at least a constant times $1+|u|^{2h_0}$. For the second function the exponential in the denominator has argument bounded by $2c$, giving the analogous bound. For negative real part of $\Lambda\cos\theta$ below $-1$, the denominator growth offsets the numerator. On the real axis both functions also have uniformly bounded total variation, by differentiation (at most a constant number of extrema).

Contour shift therefore bounds the absolute Fourier coefficients by $O(e^{-c'|a|/(h_0 A)})$, and integration by parts gives $O(1/|a|)$ for nonzero indices. Keeping $d=O(h_0 A\log(h_0 A/\nu))$ terms with sufficiently large constants gives uniform error $\le\nu$ and coefficient one-norm $O(\log(2d))$. The even Fourier series in $\theta$ is the Chebyshev expansion in $x$. The coefficients can be found to total error $O(\nu)$ by an FFT on a power-of-two grid with more than $2d$ points (increase $d$ by a constant factor as needed). Discrete aliasing into the retained modes is bounded by the sum of the omitted absolute coefficients. This costs $\widetilde O(A)$ classical operations with polylogarithmic words. For numerical stability, evaluate the second formula when $\Lambda x<-1$ by dividing through by the large exponential, truncating exponentially small terms. The first formula can likewise use reciprocal powers when $|sx/2|>1$. With polynomially small absolute rounding errors in the samples and FFT stages the total coefficient error stays inverse polynomial, since the FFT has logarithmic depth with bounded local factors. Rounding the resulting rotation angles to inverse-polynomial accuracy suffices by gate telescoping. These constructions may use larger known power-of-two normalizers $J=\widetilde O(1)$.

The first filter and a Hadamard test give a signed random variable bounded by $J$ of mean within $O(\nu)$ of $\operatorname{Tr}(B_j\rho)$ on any input state $\rho$. Multiply the Hadamard outcome by $J$. The filter is independent of $j$, so the circuit can also act coherently in $j$ with work $\widetilde O(s)$ and polylogarithmic width per sample.

For the second, first estimate the minimum of $H$ to additive one, with arbitrarily small inverse-polynomial failure probability, in $\widetilde O(\Lambda_0\sqrt N)$ operations. Here are explicit details. Use phase estimation on the walk above for $H/\Lambda_0$ with precision $1/(16\Lambda_0)$ in angle, starting with the lifted half of an $N$-dimensional maximally entangled pair. Conditional on each energy the two walk phases give the same cosine. Taking the median of logarithmically many coherent cosine estimates makes the error in each energy at most $1/8$ except for probability $\ll1/N$. Standard phase estimation has constant success above one half at this resolution with $O(\Lambda_0)$ controlled walk steps. The input is a uniform mixture on the energy labels after tracing out the other half. A threshold test therefore has success at least $1/(2N)$ if the minimum lies at least $1/8$ below the threshold and arbitrarily small inverse polynomial success if the minimum is at least $1/8$ above. Amplify by randomized Grover iterations on the entire preparation, reflecting about the all-zero input and the success flag, as in Section 3 with $O(\sqrt N)$ iterations. Repeat for confidence. Bisect the initial interval $[-\Lambda_0,\Lambda_0]$, keeping a margin $1/8$ across each midpoint to account for indifference. This yields the claimed estimate $a_0$.

Freeze that classical estimate for the lifetime of the batch. Set $H'=H-(a_0-1)I$ and $\Lambda=2\Lambda_0+3$, so the minimum of $H'$ is in $[0,2]$ on success. Its normalized block encoding follows by combining the previous one with a signed identity. Applying the second polynomial to the first half of a maximally entangled pair, the good compression component has the desired purification after normalization up to vector error $O(\sqrt N\nu)$, by the lower bound $e^{-1}/\sqrt N$ on the ideal unscaled norm. Its success probability is $\Omega(1/(NJ^2))$. Randomized Grover amplification with $O(J\sqrt N)$ iterations gives constant success. Make the choice of count coherent. Every success component has the same normalized good vector up to phase, since Grover amplification only rotates the good and bad directions of this preparation. Use logarithmically many independent coherent trials, route the first success to the output and retain all flags and garbage. The no-success branch has arbitrarily small inverse-polynomial probability and orthogonal flags. This yields a deterministic unitary for each fixed classical batch description with output marginal arbitrarily close in trace norm to the desired state, cost $G=\widetilde O(sK\sqrt N)$ and polylogarithmic width. All ancillas belong to that copy for purposes of (2). The same preparation circuit and the same frozen estimate serve each factor and its reversals.

## 6. End-to-end accounting

The prefix list costs one classical word update per round. The total initialization time for stored copies, including the batch preprocessing, is $\widetilde O(TK\,G)=\widetilde O(s\sqrt N\,K^4)$. One binary trial uses $\widetilde O(\sqrt m)$ controlled tests or inverses, each at cost $\widetilde O(sK^2)$, plus restoration. Apart from the stored inputs, tests need registers for outcome bits, sums and arithmetic and polylogarithmic work per sample. Section 3 gives a constant expected number of rounds of restoration including reapplications of the binary trial. Thus (3) bounds the total expected work by
$$
\widetilde O\big(s(\sqrt m+\sqrt N)K^4+K^{13/3}\big).
$$
The one final scale estimate fits the first term. When $\max(m,N)\ge K^{2/3}$ the routing term is absorbed.

For $\max(m,N)<K^{2/3}$ use the same MMW test interface by direct dense arithmetic each round. Compute the normalized exponential and all traces in $\widetilde O(N^3+mN^2)$ operations, sufficient for the same total bound. For clarity, divide $H_t$ by a power of two $L=O(1+\eta T)$ making its norm at most one, compute the exponential by a Taylor series and normalize. Square and normalize $\log_2 L$ times. At a density matrix the squared trace denominator $\operatorname{Tr}\rho^2$ is at least $1/N$. In trace norm a perturbation of size $u\le1/(10N)$ changes the square by at most $3u$, and its normalization by at most $10Nu$. Polylogarithmically many precision bits thus suffice across the logarithmically many stages, also allowing polynomial dimension factors per rounding step. Dense input reads and the scalar extraction fit this cost. This small-dimension branch avoids charging a superlinear routing term when a direct solver is cheaper.

Finally impose a global cutoff at a sufficiently large constant times the ideal upper bound on expected work. Markov's inequality makes the time abort probability at most $1/50$. The expectation argument applies also when trial probabilities are extreme, conditionally on each history before a new bit. Any preliminary estimates can be clipped to their prescribed ranges, and malformed final counts can be rejected, keeping the cost bounded even on failure. Union bound over the polynomially many conditional preprocessing errors, scalar estimation and binary decisions gives failure probability less than $1/20$ by choosing the stated logarithmic amplifications with sufficient constants. For recovery and circuit error, compare the capped procedure with one having exact product checks for the actual pure output circuits and exact arithmetic where needed. Clean-flag isometry errors bound the channel errors after measuring the flags, uniformly on inputs entangled with a reference. A hybrid over the capped number of calls, retaining classical histories, incurs less than $1/50$ total error by inverse-polynomial choices of precision. Equivalently gate synthesis can be charged by a separate gate-by-gate hybrid. The same preparation circuit and inverse are used coherently, so preparation bias in a measurement is already covered by the estimation tolerances. Conditioning on an individual rare restoration outcome is unnecessary.

All choices of inverse-polynomial errors can be made with fixed sufficiently large exponents since the ideal costs depend only polylogarithmically on their reciprocals. Together these estimates give success above $2/3$, including the entire adaptive trajectory. For failure target $\delta<1/3$, make the total decision, preprocessing and implementation errors per run at most $\delta/4$, increasing the cap in proportion to the new expected cost. The abort probability remains at most $1/4$. With independent restarts, the probability that the first completed run is wrong is bounded by $(\delta/4)\sum_{i\ge0}4^{-i}=\delta/3$. Stopping after $\lceil\log_4(2/\delta)\rceil$ attempts contributes at most $\delta/2$ more failure probability. This only adds polylogarithmic factors in $1/\delta$.

The construction uses classical data and live quantum states of polynomial size in the accuracy parameter with polylogarithmic dimension factors for the stored batches. Its advantage is asymptotic. It requires long coherent circuits, including reverse operations, and gives no near-term hardware claim.
