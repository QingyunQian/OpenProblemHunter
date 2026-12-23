# A sharp observation count for diffusive exclusion

## Result

For the ring process and class of preparations of [PC-90366](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90366), for each fixed $`\tau>0`$ and $`0<\varepsilon<1/2`$,

$$
\lim_{L\to\infty,\ L\ {\rm even}}
\frac{d_\varepsilon(L,\tau)}{\sqrt{2\log L/\tau}}=1.
$$

The lower bound is due to Yubo Shi in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3281). We give the upper bound. In fact the upper bound holds for **all strongly Rayleigh initial laws at half filling with site means in the prescribed interval**, even when the initial law is not specified by its means. Only exact expectations are counted. The construction does not give a stable procedure for noisy data.

The key distinction is between recovering a fluctuating path *in distribution* at a slightly earlier time and approximating a probability measure on the **entire microscopic configuration space** at the target time. The first task requires few extra probes by tightness. We prove that diffusion during the time gap converts this approximation into the second one.

## 1. Uniform facts about the marginals

Write $\mathcal L$ for the rate-one-per-bond generator on observables, $`P_s=\exp(s\mathcal L)`$, $`\lambda_k=4\sin^2(\pi k/L)`$, and $`t=\tau/\lambda_1`$. Site means evolve by the discrete heat equation, and stay in $`[1/4,3/4]`$.

The hypersimplex is the convex hull of the half-filled configurations (its vertices are integral by perturbing two fractional entries). The profiles in question are in its relative interior. Entropy maximization gives weights proportional to $`\exp(\sum_i\theta_i\eta_i)`$ on this slice. Indeed an interior mean admits a full-support law, so the maximizer has full support by the entropy derivative at zero. Lagrange multipliers then give the formula. The log-partition Hessian is the covariance, positive definite modulo constants since all particle swaps are possible. In particular the law varies continuously with the mean.

These conditional product measures are strongly Rayleigh, and symmetric exclusion preserves this property. We use negative association of each one-time marginal, by [Borcea, Brändén and Liggett](https://arxiv.org/abs/0707.2340), Corollary 4.18, Proposition 5.1 and Theorem 4.9. This also gives the corresponding inequalities for decreasing events. We need two consequences, both uniform in time and in the preparation.

* Write $`H_\eta(j)=\sum_{i=1}^j(\eta_i-1/2)`$ with $`H_\eta(0)=H_\eta(L)=0`$. Interpolate linearly on the unit interval. The laws of $`X=(H_\eta-\mathbb E H_\eta)/\sqrt L`$ are tight in $`C[0,1]`$. Indeed a centered sum over m consecutive sites has both exponential moments bounded by $`\exp(m\theta^2/8)`$ for real parameter $\theta$, by multiplying one-site bounds using negative association. Its fourth moment is at most $C m^2$ by tail integration. Thus $`\mathbb E|X(v)-X(u)|^4\le C'|v-u|^2`$ on the mesh. For distances below one mesh step use the deterministic slope bound $\sqrt L$, and otherwise split into whole steps and two endpoint pieces. Tightness follows by the Kolmogorov criterion.
* With probability $`1-o(1)`$, every cyclic interval of at least $`m_L=\lceil C_0\log L\rceil`$ bonds contains at least a fraction $`\rho>0`$ of unequal neighboring occupations (corners). For an interval of m bonds, $`m<L`$, a given binary word has probability at most $`(3/4)^{(m+1)/2}`$ by specifying only its more frequent bit. At most $`2\sum_{j\le \rho m}\binom mj`$ words have too few changes. Choose $\rho$ with binary entropy in nats below $`\tfrac12\log(4/3)`$ and take $`C_0`$ sufficiently large for a union bound over lengths and starts. The full ring follows by averaging intervals of length $L-1$. This is a fixed-time estimate, uniform in the choice of time. No assertion of pathwise regularity throughout a time interval is needed.

## 2. A smoothing lemma for two moving backgrounds

Consider two sequences of these processes starting a comparison window of length $`T_L\ge c L^2`$ for fixed $`c>0`$. Use superscripts 1 and 2. Assume that at the start

1. the two vectors of mean occupations differ by $`o(1)`$ in **unnormalized** Euclidean norm,
2. their centered interpolated X paths admit a coupling with $`\|X^1-X^2\|_\infty=o_{\mathbb P}(1)`$.

Then at the end their laws have total variation distance $`o(1)`$. The backgrounds may be far from stationary.

To prove this, note that the first condition persists by heat contraction. Thus the difference of the two anchored mean heights stays uniformly $`o(\sqrt L)`$ by Cauchy–Schwarz. Draw the coupled initial configurations from condition 2 (the anchored path with its specified mean determines the configuration). Shift the first height vertically by the least integer needed to make it everywhere at least the second, so the minimum gap is zero. The difference of heights at a lattice vertex is integral. The initial sum of gaps satisfies $`A_0=o_{\mathbb P}(L^{3/2})`$.

We use the ordered corner-flip method of [Lacoin, especially Sec. 6](https://arxiv.org/abs/1401.7296). In detail, a corner at vertex j flips its height by $+1$ at a valley or $-1$ at a peak, at rate one, including at the periodic seam. Couple equal-height corners of the same type at the same vertex synchronously. All remaining flips occur separately. This preserves order. At a contact, an upper peak forces a lower peak since the neighbors have slopes of magnitude $1/2$ and the lower path cannot exceed the upper. A lower valley likewise forces an upper valley. At positive integer gap independent single jumps cannot cross. Each marginal has the correct generator. After the initial shift we never re-anchor the evolving heights.

Write $`g_j`$ for their gap, $`A=\sum_j g_j`$, $`D=\max_j g_j`$, and q for the rate of jumps of A. Each lift has equally many peaks and valleys on the circle, so A is a nonnegative martingale with jumps $\pm1$ at equal aggregate rates, absorbed at zero. Whenever the upper marginal has the stated corner property,

$$
 A\le q\big(D/\rho+m_L^2\big).
$$

Indeed a component of positive gaps of length at least $`m_L`$ contains at least $\rho$ times its length in independently flippable upper corners. This includes the case of a fully positive ring. A shorter component has height at most its length since the gap changes by at most one per site. It contains at least one upper peak, since it begins with an upward step of the upper path and ends with a downward step. Sum the area estimates over components.

Stop when A hits zero or reaches $B=\lceil L^{3/2}\rceil$ (stop immediately if initially outside). Before stopping,

$$
D\le B/L+\operatorname{osc}(H^1_{\rm anchored}-H^2_{\rm anchored}).
$$

At each deterministic time the probability of being unstopped with $`D>M\sqrt L`$ can therefore be made uniformly small by taking M large, by condition 1 and the marginal tightness proved above. The same holds for failure of the corner property as L grows. Correlations between the two copies cause no issue here.

For $A\ge1$ the generator applied to $\sqrt A$ is

$$
(q/2)(\sqrt{A+1}+\sqrt{A-1}-2\sqrt A)
\ \le\ -q/(32 A^{3/2}).
$$

Use the second derivative for $A\ge2$ and direct evaluation at 1. On good unstopped times this is at most $`-c_M L^{-5/4}`$, by the area inequality and $`m_L^2=o(\sqrt L)`$. At every other time the stopped drift is nonpositive.

For precision about the initial tail, select deterministic $`\delta_L\downarrow0`$ sufficiently slowly that $`E_L=\{A_0\le\delta_L L^{3/2}\}`$ has probability tending to one. On this event the probability mass hitting the upper barrier is at most $`\delta_L`$ by optional stopping. Multiply the stopped drift identity by the initial indicator of $`E_L`$. Nonnegativity bounds the expected good unstopped time on this event by $`c_M^{-1}\sqrt{\delta_L} L^2`$. Divide by $`T_L`$. The expected fraction of bad unstopped time is at most the supremum of its one-time probabilities by Fubini. Consequently the probability of not having coupled by $`T_L`$ is bounded by

$$
\mathbb P(E_L^c)+\delta_L+c^{-1} c_M^{-1}\sqrt{\delta_L}
+\sup_{s\le T_L}\mathbb P(\text{unstopped and bad at }s).
$$

First let L grow and then M grow. This proves the lemma by the coupling inequality. In particular, a union bound over all microscopic clock times, which could cost a logarithmic loss, is unnecessary.

## 3. Observables and uniform decoder

Fix any $`\alpha>0`$. Take

$$
 K=\left\lceil (1+\alpha)\sqrt{\log L/(2\tau)}\right\rceil,\qquad
 t_0=\gamma t,\qquad (1+\alpha)^{-2}<\gamma<1 .
$$

Use the $2K$ real sine and cosine occupation coefficients at time t. Identical readings imply identical low-frequency mean coefficients at $`t_0`$, since none of the heat multipliers vanish. The constant mode is fixed. For any two such preparations the difference of their mean occupation vectors at $`t_0`$ has Euclidean norm at most

$$
 \sqrt L\exp(-\lambda_{K+1}t_0)=
 L^{(1-\gamma(1+\alpha)^2)/2+o(1)}=o(1).
$$

This uses the smallest eigenvalue on the omitted frequencies, with negative frequencies paired with positive ones. The window $`t-t_0`$ has length asymptotic to $`(1-\gamma)\tau L^2/(4\pi^2)`$.

The extra observations address the fluctuation example in the proposal. Fix an enumeration of all finite lists of rational positions $`x_j\in[0,1]`$ and rational weights $`a_j`$. For each list define on the discrete configuration space

$$
 F(\eta)=\exp\!\left(i\sum_j a_j H_\eta(x_j)/\sqrt L\right)
$$

where the argument of H here is in unit-interval coordinates with interpolation. Use the real and imaginary parts of the following **present-time observables** for the first $`m=\lceil(\log L)^{1/4}\rceil`$ lists,

$$
 G=\exp[-(t-t_0)\mathcal L] F .
$$

Every G is a fixed finite vector, specified before the input law is known. Its expectation under the law at t equals that of F at $`t_0`$ by the finite-state semigroup identity. This use of the inverse on test functions is legal for the exact-expectation question. One may divide each observable by a known upper bound on its maximum absolute value. Precision requirements after this normalization can be severe.

Suppose two preparations have identical readings. For each fixed list, the characteristic functions for the **centered** paths at $`t_0`$ then differ by $`o(1)`$. Indeed the uncentered versions agree eventually, and the centering phases differ by at most $`\sum_j |a_j|`$ times the $`o(1)`$ mean-vector norm above. By tightness, on any subsequence there is a further one on which both centered laws converge weakly. The limits have identical rational finite-dimensional characteristic functions. By continuity in the weights and determination of continuous-path laws by rational times, the two limits coincide. By the Skorokhod representation theorem on the separable complete path space, there exist couplings with the paths converging to each other in probability on this further subsequence. For example, couple each to the same limit path using conditional distributions. Section 2 now applies. Since this argument works for any sequence of equal-reading pairs, the **supremum** of final total variation distances within observation fibres tends to zero. Otherwise select a contradicting subsequence of pairs.

Decode by choosing any admissible profile consistent with the readings and returning its evolved law. For definiteness minimize its coordinates successively on the compact fibre, with any default output on unattained readings. The corresponding construction for all strongly Rayleigh laws uses the compact closure of the admissible initial laws (real stability is closed under coefficient limits for normalized probability polynomials). No complexity bound on the decoder is used. Applying the known trajectory kernel cannot increase total variation.

There are $2K+2m$ real observables. For any fixed tolerance the preceding construction works for all sufficiently large L. Thus the normalized limsup is at most $1+\alpha$ for every $`\alpha>0`$. The argument also gives a bounded number of extra tests for each fixed $\alpha,\tau,\varepsilon$, without an effective bound. Otherwise one could find failures at arbitrarily large L for arbitrarily long initial portions of the enumeration, contradicting exactly the same subsequence argument. We used growing m above to give explicit probes.

## 4. Matching obstruction from the proposal

For completeness we restate Shi's lower-bound argument. Take $`K_-=\lfloor(1-\delta)\sqrt{\log L/(2\tau)}\rfloor`$ for fixed $`0<\delta<1`$. In the first $`K_-`$ real Fourier pairs consider mean profiles $1/2+v$ on the sphere with $`\|v\|_2=\sqrt L/(4\sqrt{2K_-})`$. The orthogonal projection onto this Fourier space has diagonal $`2K_-/L`$, so the profiles satisfy the site constraints. Any fewer than $`2K_-`$ expectation readings give a continuous map admitting an equal-reading antipodal pair by Borsuk–Ulam. Its evolved means are at distance at least $`2\|v\|_2 e^{-t\lambda_{K_-}}\to\infty`$.

For either law the covariance has nonpositive off-diagonal entries and zero row sums by negative association and fixed total number. Each diagonal is at most $1/4$, so its operator norm is at most $1/2$. Projection along the difference of means and thresholding at the midpoint separates the two laws with both errors tending to zero by Chebyshev. Their total variation tends to one, incompatible with a common decoder at tolerance below $1/2$. Letting $\delta$ decrease proves the lower bound and hence the limit.

The leading count is thus determined by the decaying mean modes even though using only these modes need not suffice. The extra probes are what allow different surviving fluctuation laws at the same mean. No equilibrium Gaussian approximation is assumed.

## 5. A discrete staircase at later times

The same method gives an additional statement when the scaled time grows. Fix a nonnegative integer j. If the scaled times obey

$$
 \tau_L(j+1)^2-\tfrac12\log L\longrightarrow+\infty,\qquad
 \tfrac12\log L-\tau_L j^2\longrightarrow+\infty ,
$$

then for all sufficiently large even L the least count is **exactly $`2j`$**, allowing a constant decoder with no observations for $j=0$. Thus between consecutive logarithmic thresholds no extra fluctuation probes are needed. We make no claim in the bounded transition windows.

For the lower bound repeat Section 4 with fixed j in place of $`K_-`$, omitting it for $j=0$. For the upper bound retain just j Fourier pairs and put the start of the comparison window at scaled time

$$
 \tau'_L=\tfrac12\left(\tau_L+\frac{\log L}{2(j+1)^2}\right).
$$

The omitted-mode estimate gives $`o(1)`$ mean distance there. Indeed $`\lambda_{j+1}/\lambda_1=(j+1)^2(1+O(L^{-2}))`$, with a negligible error on the logarithmic threshold and a strictly positive multiplier on the diverging surplus. The time remaining in units of $L^2$ diverges.

Take any initial coupling at that comparison time. Section 1 gives $`A_0=O_{\mathbb P}(L^{3/2})`$ after lifting. For any fixed large K truncate the initial event at $K L^{3/2}$ and stop instead at $\lceil K^2 L^{3/2}\rceil$. The upper-barrier probability on this event is at most $1/K$. For fixed K and then sufficiently large M, the bad unstopped fraction remains small by the same oscillation estimate, with $K^2$ replacing 1 in the bound on the scaled average gap. Expected good unstopped time is at most $`C(K,M)L^2`$, negligible compared to the available window. Given a desired error, choose K for its initial tail and barrier, M for the bad fraction and finally L. This proves uniform coupling and the staircase.
