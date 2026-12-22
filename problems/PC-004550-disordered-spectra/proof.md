# PC-4550 · A finite-size transfer test and an exact obstruction

## Partial result and scope

Three statements have different domains. Section 2 concerns a calibrated mixture of two widths per model, with a single width draw for the entire chain. Section 3 evaluates one affine predictor on independent, fixed-width samples at their observed means. Section 4 proves non-identification for a larger class allowing correlated fields. The existence of a more general common law for fixed-width iid chains remains open, as does the thermodynamic question.

## 1. Model and comparison variables

Use open spin-half chains, $S=\sigma/2$,

$$
H=\sum_{i=0}^{L-2}\mathbf S_i\cdot\mathbf S_{i+1}
+J_2\sum_{i=0}^{L-3}\mathbf S_i\cdot\mathbf S_{i+2}
+W\sum_{i=0}^{L-1}g_i S_i^z .
$$

H has $J_2=0$ and independent uniform $g_i$ on $[-1,1]$. F has $J_2=1/2$ and the same field distribution. Q is an additional quasiperiodic comparison with $J_2=0$, $g_i=\cos(2\pi[i(\sqrt5-1)/2+u])$ and uniform random phase $u$ in $[0,1]$. The primary test is H against F, so no change from random to quasiperiodic fields is needed. Work at total $S^z=0$, dimensions 252, 924 and 3432 at $L=10,12,14$. Almost surely the fields remove reflection, spin reversal and total-spin symmetry. Complex conjugation in this real basis is an antiunitary squaring to one. The comparison is within the orthogonal class.

Sort the full sector spectrum. Discard $\lfloor D/4\rfloor$ levels from each end. For each allowed starting rank define $r_i^{(k)}$ as the smaller divided by the larger of the two consecutive $k$-level spans $E_{i+k}-E_i$ and $E_{i+2k}-E_{i+k}$. Take a mean within each realization, then an ensemble mean $R_k$. Likewise average the empirical adjacent-ratio CDF at $0.1,0.25,0.5,0.75,0.9$. The target $R_1=0.46$ is between the Poisson value about .386 and the orthogonal chaotic value about .53. Ratios avoid any density unfolding.

To test transfer in unfolded coordinates, take the centered maximal set of whole blocks of 48 gaps. Divide gaps within each block by the block mean and subtract one to obtain $a_i$. Report means of $a_i a_{i+h}$ for $h=1,8$ and $V_8=\langle(\sum_{j=0}^7 a_{i+j})^2\rangle$ over allowed positions within blocks. This particular local unfolding induces correlations itself. Compare identically processed spectra and use ratios as the primary endpoint. $V_8$ measures fluctuations of a span at fixed rank increment.

These choices follow the finite-system question in [Sierant et al.](https://arxiv.org/abs/2403.07111). Sample fluctuations, random versus quasiperiodic differences and the importance of several scales are established themes, see [Sierant and Zakrzewski](https://arxiv.org/abs/1808.02795), [the two-parameter plasma analysis](https://arxiv.org/abs/1907.10336) and [the sample-fluctuation comparison](https://arxiv.org/abs/2301.11132). The test here is a numerical prediction from one microscopic random-field model to another with independent checks at fixed disorder. It does not fit or reject the full multivariable random-matrix proposals in [the crossover literature](https://arxiv.org/abs/2603.23616).

## 2. Matching and the principal test

For each model and size let $A,B$ denote the sample averages at the lower and upper disorder amplitudes. Mix whole realizations with lower-amplitude probability $p=(.46-B_1)/(A_1-B_1)$. This defines a whole-chain mixture at fitted weight $p$. Matching is exact for the interpolated **sample means** and the fitted weight has sampling uncertainty. In H and F, conditional on $W$, the site fields $h_j$ are iid uniform on $[-W,W]$. Unconditionally, if $W$ equals $w_a,w_b$ with probabilities $p,1-p$, then for $j\ne k$
$$
\operatorname{Cov}(h_j^2,h_k^2)
=\operatorname{Var}(W^2/3)
=p(1-p)(w_a^2-w_b^2)^2/9>0
$$
for distinct positive widths and interior weights, by conditional independence. Thus even the nominally matched H–F comparison does not sample iid fields at a single intermediate width. Q has a shared random phase even at fixed width. We need no assumption that an intermediate Hamiltonian has linearly interpolating statistics. Independent fixed-amplitude checks follow below. For each pair of amplitudes we use 2560 realizations **per endpoint** at 10 sites, 1664 at 12 and 160 at 14. The pilot is excluded.

|L|model|amplitudes|$p$|$R_4$|$R_8$|$R_{16}$|$\Pr(r^{(1)}\le .1)$|
|---:|---|---|---:|---:|---:|---:|---:|
|10|H|1.50, 1.87|.6052|.68543|.77387|.84379|.08359|
|10|F|2.02, 2.48|.4040|.68098|.76524|.83329|.08160|
|10|Q|1.02, 1.29|.6424|.68165|.77141|.82147|.08247|
|12|H|1.59, 1.94|.6111|.68175|.76580|.83202|.08388|
|12|F|2.22, 2.73|.4934|.67940|.76267|.82823|.08206|
|12|Q|1.08, 1.34|.4937|.67305|.75898|.82121|.08125|
|14|H|1.65, 2.06|.4591|.68097|.76274|.82662|.08527|
|14|F|2.38, 2.88|.3711|.67765|.76025|.82377|.08353|
|14|Q|1.13, 1.39|.3209|.67126|.75303|.81759|.08098|

The transfer hypothesis at a fixed $L$ is that the conditional curve for a statistic $Y$ versus $R_1$ learned from H predicts F. Here is the direct matched comparison. Intervals use 3000 independent cluster bootstrap replicates, resampling entire disorder realizations within each endpoint and recomputing the matching weights. Individual adjacent or overlapping spacings are never counted as independent realizations.

|L|$R_8$ H minus F|99% interval|inner-window difference|$V_8$ H minus F (95% interval)|
|---:|---:|---|---:|---|
|10|.00862|[.00644,.01057]|.00815|−.271 [−.326,−.215]|
|12|.00313|[.00184,.00458]|.00312|−.112 [−.153,−.075]|
|14|.00249|[−.00044,.00534]|.00267|−.072 [−.153,.004]|

The inner check repeats the quarter-trimming operation inside the retained half and rematches its own $R_1$. The 14-site H–F result is inconclusive at 99%. At that size H–Q differs in $R_8$ by .00971 with a 99% interval [.00710,.01222]. Additional statistics and intervals are exploratory. No simultaneous claim for all pairs and observables is intended.

## 3. Independent fixed-amplitude prediction

For any statistic $Y$ train only on the two H endpoints at the same $L$,

$$
\widehat Y_L(x)=B_Y+(x-B_1)(A_Y-B_Y)/(A_1-B_1).
$$

The input $x$ is the observed mean adjacent ratio of the new batch. No higher-order statistic of that batch is used as a predictor. Use new seeds and one fixed width per model. The validation sets contain 4096 H and 4096 F realizations at 10 sites and 3072 of each at 12 sites.

|L|test model, $W$|$x$|observed $R_8$|observed minus predicted $R_8$ (95%)|largest absolute error on five CDF ordinates|
|---:|---|---:|---:|---|---:|
|10|H 1.646|.45924|.77237|−.00086 [−.00249,.00073]|.00106|
|10|F 2.294|.46021|.76526|−.00878 [−.01039,−.00714]|.00345|
|12|H 1.726|.46037|.76549|−.00063 [−.00176,.00050]|.00102|
|12|F 2.478|.45865|.76082|−.00386 [−.00496,−.00275]|.00216|

For each row the maximum CDF error plus the bootstrap 95th percentile of the maximum absolute centered change over the five ordinates is below .00487. This gives a useful precision scale for coarse transfer on the tested grid. Some differences are statistically resolved even when small. We do not claim equality of the CDFs or a bound between grid points.

The predicted $R_8$ is consistent with independent H data but too large for F. Differencing the two test residuals gives H–F .00792 [.00618,.00961] and .00323 [.00214,.00435]. The raw unadjusted differences are .00712 and .00467. The same adjusted contrasts for $V_8$ are −.283 [−.342,−.222] and −.132 [−.174,−.093]. The lag-one unfolded gap covariances are also more negative for H, whereas the lag-eight contrast is unresolved at these sizes. Details are in [the numerical record](results.txt). The fixed-width experiment tests only the H-trained affine rule at the observed holdout means. Writing $x_H,x_F$ for those means and $b$ for the fitted H slope, the adjusted contrast is exactly $(Y_H-Y_F)-b(x_H-x_F)$. Any other slope $b'$ changes it by $(b-b')(x_H-x_F)$. A common nonlinear curve could therefore produce unequal residuals. Without a curvature bound, holdout tests at unequal means cannot identify the contrast at a shared mean. The bootstrap quantifies sampling error for the specified prediction procedure only.

## 4. An exact obstruction for general disorder ensembles

Here is a separate non-identifiability result. It does not rely on numerical precision or suggest that iid fields themselves are fine tuned. At fixed $L=10$ in the interacting H chain, one can preserve the full probability distribution of **each** individual adjacent ratio, even the distribution of each individual level and gap, while changing the joint distribution of two consecutive ratios. All single-site and nearest-neighbor field laws can be held fixed. The price is allowing correlated disorder.

First choose a smooth field density positive on a particular open patch. Such support can be included with arbitrarily small mixture weight in a crossover ensemble to keep its mean ratio intermediate by continuity. For field values near $h_i=M3^i$ at sufficiently large finite $M$, the ordered configurations in the half-filled sector approach the binary order of fixed-weight strings, as the field sums are superincreasing. More precisely scale the Hamiltonian by $1/M$. The limiting diagonal spectrum is simple, so derivatives of its levels in the rescaled fields converge to the configuration spin vectors. For zero-based ranks 65 through 68 in the bulk, three successive leading gaps are

$$
A=h_2-h_1,\qquad B=h_1-h_0,\qquad C=h_0-h_1-h_2+h_3.
$$

In units of $M$ these are 6, 2 and 16. The ratio pair $(B/A,B/C)$ has absolute Jacobian determinant $B/(AC^2)>0$ with respect to $(h_0,h_3)$. Thus the actual interacting ratio pair $G$ has rank two in those variables on an open patch. Shrink to avoid branch ties of the finitely many ratios. In the diagonal limit adjacent gaps cannot agree identically on an open set since three distinct binary configurations cannot form an arithmetic progression. Generic nearby fields and large finite $M$ therefore suffice.

Write $u=h_0,v=h_3$ and treat the other coordinates as parameters. List as scalar functions $f_j$ all desired individual levels, gaps and ratios and also $u,v$. Let the list have length $N$. On a smaller patch there is a nonzero smooth differential operator $D$ in $u,v$, with variable coefficients, annihilating every $\varphi(f_j)$ for every smooth $\varphi$. Indeed, take all partial derivatives of orders 1 through $m$ as prospective terms. The chain rule imposes at most $Nm$ homogeneous pointwise conditions (one for each outer derivative order for each $j$). There are $(m+1)(m+2)/2-1$ coefficients. Choose $m>2N$ and restrict to a patch of constant maximal matrix rank. An invertible minor gives a smooth nonzero null vector there.

At a point where $D$ is nonzero, the inverse function theorem for $G$ allows a smooth test $\psi$ of the pair with $D(\psi\circ G)\ne0$ there, by prescribing a finite jet in the two local coordinates. Take a nonnegative smooth bump $b$ supported where this expression has one strict sign. Add or subtract a sufficiently small multiple of $D^*b$ from the original density, with $D^*$ the formal Lebesgue adjoint. The results are nonnegative probability densities because the change has compact support in the positive patch and integrates to zero. Integration by parts preserves all listed scalar laws but changes the expectation of $\psi(G)$. Since the operator differentiates only $u,v$ and kills functions of either individually, the change even integrates out to zero conditional on all coordinates except $u$, and likewise for $v$. No nearest-neighbor pair contains both sites 0 and 3. Thus all nearest-neighbor field distributions agree. This establishes an exact limitation of marginal matching, independent of the particular interpolation used above.

### Strengthening to all proper field marginals

One of the two ensembles may even be **iid uniform at a single sufficiently large width**. The other can agree on the joint field law of every proper subset of the ten sites. Only the latter ensemble is correlated. This gives no pair of distinct iid ensembles at matched $R_1$.

Use the half-filled basis in ascending binary order, with level indices starting at zero. Consider levels 123 through 126 (all inside the retained half). The leading gap coefficient rows in fields $h_0,\ldots,h_9$ are
$$
 a=(0,0,-1,1,0,0,0,0,0,0),\quad
 b=(0,0,0,-1,1,0,0,0,0,0),\quad
 c=(1,1,1,1,-1,-1,-1,-1,-1,1).
$$
At the scaled field $h/M=(1,3,\ldots,3^9)$ the gaps in units of $M$ limit to $18,54,9922$. Take the pair of consecutive adjacent ratios $G=(A/B,B/C)$ formed from these three gaps. The leading gradients in scaled fields are proportional to $54a-18b$ and $9922b-54c$. Their restriction to coordinates 2 and 0 has rank two, and the second gradient is nonzero in every coordinate. These open conditions persist on a patch for large finite $M$ by smooth perturbation of the simple spectrum of $H/M$. Pick any uniform box containing the patch in its interior.

Use the same scalar list as above, with $N$ entries. Now take as prospective terms
$$
 \partial_0^j\partial_2^k\left(\prod_{\ell=0}^9\partial_\ell\right),\qquad j+k\le m .
$$
There are $(m+1)(m+2)/2$ terms against at most $N(m+10)$ constraints, so for large $m$ a nonzero smooth null operator exists as before. At a point of nonzero top order on the patch, its principal symbol on the span of $dG_1,dG_2$ is a nonzero polynomial. Indeed the ten linear factors are nonzero there by the second gradient, while the remaining nonzero homogeneous polynomial in coordinates 0 and 2 stays nonzero by rank two. Choose a linear combination of the two ratios where this symbol is nonzero, subtract its value at the point and raise to the operator order. This test annihilates lower jets and has nonzero image under the operator. A compact bump of the appropriate sign again yields a perturbation changing the pair law. Each term of its formal adjoint integrates to zero over **any one** field since it contains that derivative outside the product with the coefficient. Thus every proper marginal is unchanged. Starting from the uniform density, retain it as the first law and perturb only the second. The construction also works inside an everywhere-positive iid density. No assertion about the widths in the numerical table follows from this large-field construction.

## 5. Verification and boundaries

The [independent implementation](verify.py) constructs tensor-product spin operators in the full space before projection. For one realization of each model at size 10, the maximum spectral difference from the bit-sector implementation is below $5\,10^{-14}$. It also checks the two orderings and derivative tests of Section 4. The main and holdout archives contain 26,304 and 14,336 realization rows respectively. The [reproduction instructions](README.md) include seeds, batch sizes and the fast analysis path.
