# Sharp information orders for both sampling geometries and the first scattered Fourier thresholds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Results

Write $D=G_L(0)$ for the on-site variance and $a=L/\sqrt K$. Condition on the design, including site labels. For scattered sampling the bounds on mutual information are in design expectation. All logs are natural. Uniformly for $1\le K\le L^2$ (square $K$),
$$
 I_{\rm square}\asymp 1+K/\sqrt D,\qquad
 {\mathbb E}_{\cal S} I_{\rm scattered}\asymp K\sqrt{(1+\log a)/D},\qquad
 D=\frac{\log L}{2\pi}+O(1).
$$
Here and throughout the field is centered in law. The random constant Fourier mode is retained, as prescribed by the covariance.

For a contiguous square with $K=o(L^2)$, **no** real Fourier component reaches the half-variance target for all sufficiently large $L$. For scattered sampling with $K/\log L\to c<\infty$, the mean posterior/prior ratio of each fixed real mode of frequency $p\in\mathbb Z^2$ tends in design probability to
$$
 \left(1+\frac{4c}{1+4\pi^2|p|^2}\right)^{-1}.
$$
Off the tie values the number reaching the target therefore converges in probability to $\#\{p:1+4\pi^2|p|^2<4c\}$, counting both signs for each sine/cosine pair. No additional high-frequency modes qualify. When $K/\log L\to\infty$ every fixed finite set eventually qualifies in probability.

For $K=o(\sqrt{\log L})$ scattered patterns are uniformly flat **even in relative error** in probability. This rules out inverse-rank decay on any interval with diverging ratio of endpoint ranks there. Compact patterns put asymptotically all mass on the two constants if $\log(2K)=o(\sqrt D)$. This excludes any extended inverse-rank regime carrying nonvanishing mass for such patches. Rare tails and other regimes are distinguished below.

## Green function estimates

Use the real sine/cosine basis $F_p$ orthonormal for the **uniform probability** measure on the lattice, including the usual single real modes at self-inverse frequencies. The field is
$$
 \phi(x)=\sum_p\sqrt{a_p}F_p(x) Z_p,\qquad
 a_p=[1+4L^2\textstyle\sum_i\sin^2(\pi p_i/L)]^{-1}
$$
with independent standard normals $Z_p$. Here $|F_p|\le\sqrt2$. In each pair the two squared basis functions add to two. Center frequencies at the origin, so $a_p\asymp(1+|p|^2)^{-1}$. In the variance sum, replacing $a_p$ by $(1+4\pi^2|p|^2)^{-1}$ costs $O(1)$ by Taylor's bound $O(L^{-2})$ per term. Comparing unit cells with the radial integral gives the stated $D$ since the gradient error is summable. In particular $D$ is comparable to $1+\log L$. Parseval gives
$$
 L^{-2}\sum_x G_L(x)^2=\sum_p a_p^2=O(1).
$$
For sites separated by at most $r$, summing $C a_p\min(1,|p|^2r^2/L^2)$ gives increment variance at most $C\log(2+r)$.

The conditional variance of $\phi_x$ given the field outside a box of radius $r$ around $x$ is at least $c_0\log(2+r)$ for $1\le r\le L/4$. Indeed it equals the maximum of $f(x)^2/\mathcal E(f)$ over functions supported inside, with
$$
 \mathcal E(f)=\sum_{\{i,j\}\ {\rm edges}}(f_i-f_j)^2+L^{-2}\sum_i f_i^2 .
$$
This follows by inverting the corresponding precision submatrix. Use $f(y)=[\log(r/(1+\|y-x\|_\infty))]_+$. The gradient term is $O(\log r)$ by shell counting and the mass term is $O(r^2/L^2)$ by summing the squared logarithm. Use a delta function for bounded radii.

## Lower information bounds

Apply the entropy chain rule to the bits, subtracting the sum of their individual conditional entropies given the field. For a selected site with no other observation inside radius $r$, further condition its first entropy on the entire field outside that box. Earlier bits now give no information about the interior. The contribution is bounded below by the conditional mutual information of a single logistic bit with a Gaussian $m+\sqrt v Z$, where $m$ is an independent Gaussian of variance $D-v$ and $v\gtrsim\log(2+r)$. If the only available box is a single site, $v=1/(4+L^{-2})$ for the ordinary lattice.

This mutual information is at least $c_1\sqrt{v/D}$. On $|m|\le\sqrt v$ the success probabilities for $Z>2$ and $Z<-2$ are separated by a constant, since $v$ is bounded below. Both events have fixed positive probability. Strong concavity of binary entropy then gives a constant Jensen gap. The event for $m$ has probability at least a constant times $\sqrt{v/D}$, including the degenerate case.

For the patch sum the single-site bound and use also the first bit, which gives order one. For uniform sampling without replacement, conditional on selection of $x$, a box of radius a sufficiently small constant times $a$ is free of other samples with probability bounded away from zero by the union bound. For bounded $a$ use a single site. This proves both lower orders.

## Upper bounds without a spurious double logarithm

Represent each bit as the sign of $\phi_x$ plus an independent standard logistic variable. In any square of side at most $r$ containing $m\ge2$ observed sites,
$$
 \Pr(\text{both signs occur})\le
 C\frac{\sqrt{\log(2+r)\log(2m)}+\log(2m)}{\sqrt D}.
$$
If $\log(2+r)$ is a fixed sufficiently large fraction of $D$, the bound is trivial with an enlarged constant. Otherwise regress all field values against one site's Gaussian $X$. Their coefficients are $1-\mathrm{Var}(\phi_y-X)/(2D)\ge1/2$, and the residuals are independent of $X$ with variance $O(\log(2+r))$. For both signs to occur, $|X|$ must be below twice the maximum absolute residual-plus-logistic noise. Apply the Gaussian density bound for $X$ and integrate union bounds for the two maxima. All constants are absolute.

Publicly fix a dyadic square tree over the design, padding by empty sites to the next power of two. Encode a node by two bits for all-zero, all-one or mixed. Send children only for mixed nodes. The design specifies empty children. This is a prefix code, so entropy is at most a constant times one plus the sum of mixed-node probabilities. For a contiguous patch, side $r=2^j$ has $O(K/4^j)$ nodes with $m\le4^j$. Summing $C K(1+j)4^{-j}/\sqrt D$ proves the upper bound.

For random sites, take the smallest tree scale at least $a$ as the bottom, then send the actual $m$ signs of any mixed bottom node. At scale $r\asymp a2^j$ there are $O(K4^{-j})$ nodes with expected occupancy at most $C4^j$. Jensen's inequality in the mixed-node estimate bounds the average numerator by
$$
 C[\sqrt{(1+\log a+j)(1+j)}+1+j].
$$
At the bottom the additional factor $m$ costs a constant since occupancy has uniformly bounded second moment by hypergeometric sampling and $m\log(2m)\le C(1+m^2)$. The series gives the claimed upper order for entropy, hence also information. Its order absorbs the root cost as $K(1+\log a)\gtrsim D$. This last coding argument uses no Gaussian observation approximation.

## Why a small patch learns no individual Fourier coefficient to half variance

Even an oracle revealing the continuous field on a set $S$ gives variance reduction for $Z_p$ of only
$$
 h_S^T G_{SS}^{-1} h_S
 =\min_{f|_S=h_S}\mathcal E(f),\qquad h=\sqrt{a_p}F_p .
$$
This is Gaussian regression followed by Schur complementation. Uniformly over all frequencies, $|h|\le C$ and nearest-neighbour changes are at most $C/L$. For a square of side $b=\sqrt K=o(L)$ multiply $h$ by a cutoff equal to one on the square, logarithmically decreasing in radius from $2b$ to $R=\sqrt{bL}$ and zero beyond. For all sufficiently large $L$ this fits without wrapping in a suitable chart. The cutoff gradient energy is $O(1/\log(R/(2b)))$ by the same shell sum. The remaining product-rule and mass costs are $O(R^2/L^2)$. Thus **uniformly** the oracle reduction is $o(1)$. A randomized binary channel cannot do better for squared loss.

## Scattered sampling at the first Fourier thresholds

Here the sample positions are known and random. Let $K/\log L\to c<\infty$. The following argument controls both the observation nonlinearity and the dependence of the unsampled modes.

**Approximation by finitely many latents.** Retain all frequencies up to a fixed radius $P$, including both members of every sine/cosine pair. The remaining covariance has constant diagonal $D_P=D-O_P(1)$, where the constant in this particular estimate depends only on the fixed cutoff. After restriction to the design and division by $D_P$ it is $I+E$. By the off-diagonal Parseval estimate and sampling without replacement,
$$
 {\mathbb E}_{\cal S}\|E\|_F^2
 \le\frac{K(K-1)}{D_P^2}\frac{N}{N-1}\sum_{|p|>P}a_p^2
 \le C_c/(1+P)^2
$$
for large $L$ at fixed $P$. Thus in the iterated limit $L\to\infty$, then $P\to\infty$, the residual can be replaced by independent Gaussians of variance $D_P$. On $\|E\|_F\le1/2$ the Gaussian relative entropy is at most $C\|E\|_F^2$ from the log determinant. The resulting total variation bound also holds jointly with the retained latents after applying the binary channel. It controls the mean posterior variance, i.e. Bayes squared risk. To see this for an unbounded normal target, clip the target at $\pm B$, optimize over predictions in that interval, and use the bounded loss estimate. The square roots of optimal risks for clipped and original targets differ by at most their $L^2$ distance, uniformly in the experiment. Send $B$ to infinity after making the distance between experiments small.

**Risk for a fixed retained vector.** At site $i$ write $b_i=(\sqrt{a_p}F_p(x_i))_{|p|\le P}$ and $z$ for the retained standard normal vector. In the independent-residual experiment the conditional success probability is
$$
 p_i(z)=\mathbb E\,\Phi((b_i^Tz+\eta)/\sqrt{D_P})
 =\tfrac12+(b_i^Tz)/\sqrt{2\pi D_P}+O(D_P^{-3/2}),
$$
uniformly on compact $z$ sets, where $\eta$ is symmetric logistic with finite third absolute moment. $\Phi$ is the standard normal cdf. The bound follows by Taylor expansion with bounded third derivative. With $s_i=2\sigma_i-1$ under the reference law of independent fair signs, the log likelihood ratio is therefore
$$
 z^T U_L-\tfrac12 z^T J_L z+o(1),\qquad
 U_L=\sqrt{2/(\pi D_P)}\sum_i b_i s_i,\qquad
 J_L=\frac{2}{\pi D_P}\sum_i b_i b_i^T .
$$
The error on compacts is $O_P(K D_P^{-3/2})$ with a cutoff-dependent constant. Orthonormality and the sampling variance bound for bounded functions give $J_L\to J=\mathrm{diag}(4c/(1+4\pi^2|p|^2))$ in design probability. For $c=0$ the norm bound suffices. In the fair-sign law the finite-dimensional central limit theorem gives $U_L\Rightarrow N(0,J)$ along designs with this Gram limit, since the largest summand tends to zero.

For clarity, convergence of log likelihoods here suffices for **Bayes risk**, not only pointwise hypothesis tests. First truncate the prior to a ball. The prior integrals of likelihood times $1,z_j,z_j^2$ converge jointly by the uniform expansion. If these are $M_0,M_1,M_2$, the posterior reduction term in the risk formula is $\mathbb E_0[M_1^2/M_0]$ under fair signs. The integrand is bounded by $M_2$ and is uniformly integrable since on the ball the likelihood second moment is bounded by $\prod_i(1+4(p_i-1/2)^2)\le e^{C K/D_P}$. Removing the prior cutoff changes optimal risk by a vanishing amount uniformly: use the truncated optimal predictor bounded by the radius on the discarded normal tail for the upper bound, and discard the nonnegative tail loss for the lower bound. The limiting Gaussian shift has posterior covariance $(I+J)^{-1}$. Every fixed mode's limit is independent of additional retained frequencies. The preceding total variation approximation thus proves the stated formula for the original channel.

**No escaping high modes.** On the same small-$E$ event, the full sampled continuous covariance dominates $D_P I/2$. Hence all modes outside the retained set have oracle reduction at most $4K\sup_{|p|>P}a_p/D_P$. Taking $P$ large makes this less than half while the probability of the exceptional event becomes arbitrarily small. Together with the finite-set result this proves the count away from ties. For $K/\log L\to\infty$, retain a uniformly random subset of size $\lfloor c\log L\rfloor$ for a sufficiently large fixed $c$. More observations can only decrease the response-averaged posterior variance conditional on a nested design. This proves the assertion for any fixed set, without claiming the rate of growth of the total count.

## Rank and near-uniformity

For scattered sites take $P$ empty in the residual argument. When $K=o(\log L)$ the KL divergence of the pattern law from uniform is $O_{\mathbb P}(K^2/D^2)$ by Gaussian data processing. Thus the information is actually $K(\log 2-\mathbb E h(\mathrm{logistic}(\phi_x)))-o_{\mathbb P}(1)$, where $h$ is binary entropy in nats. For $K=o(\sqrt{\log L})$ the following stronger assertion holds:
$$
 \max_s|2^K\Pr(\sigma=s\mid{\cal S})-1|\longrightarrow0
$$
in design probability. Indeed under independent standard Gaussians passed through the logistic observation channel at scale $\sqrt D$, conditional on **any** pattern the squared norm is still $\chi_K^2$. This follows from symmetry at each absolute value. The Gaussian density ratio for covariance $I+E$ is bounded above and below by $\exp[\pm C(\|E\|_F^2+\|E\|_F\|Z\|^2)]$ on the small-$E$ event, using zero diagonal for the determinant term. Average conditionally and use the chi-square moment generating function. Since $K\|E\|_F=O_{\mathbb P}(K^2/D)=o_{\mathbb P}(1)$ this gives the uniform conclusion. For the patch apply the mixed-node estimate to the root. Its two constant patterns share probability $1-o(1)$ by symmetry in the indicated regime. An inverse-rank law over a diverging multiplicative span cannot then carry fixed positive mass.

## Limits and checks

The information estimates cover all sample sizes. The rate of growth of the half-resolved mode count well above the scattered threshold and for extensive patches, exact ties, and the possibility of an inverse-rank tail in other regimes remain open here. In particular, concentration on two patterns does not control the shape of the remaining rare probabilities. The verifier checks the exact Green normalization, Parseval, continuous-field oracle regression and a one-component Gaussian sign experiment by direct binomial integration. Small lattices have large additive constants in $D$ and are not reliable tests of the asymptotic thresholds.
