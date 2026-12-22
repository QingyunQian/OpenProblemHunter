# PC-10657 | Tempered summation without a particle-number factorial estimate

Assume a positive mass gap per particle $m$, finitely many species and well-defined fixed-sector terms, including the chosen prescriptions for disconnected contractions and crossing poles. First I give an equivalence applying also to interacting factorizing scattering. Then I verify a sufficient condition for a family of infinitely many nonzero crossed blocks.

## Exact finite-window criterion

Use intermediate **total two-momenta** $P_1,\ldots,P_{n-1}$ as Fourier variables dual to consecutive coordinate differences. Translation invariance strips the overall delta. A Schwartz test of these variables is equivalent to a Schwartz test of the original coordinates after integration in the common translation direction (a continuous surjection with a Schwartz right inverse). Let $T_\nu$ denote the spectral distribution for a tuple of intermediate particle counts. The support obeys $P_j^0\ge m\nu_j$. Fix the exhaustion, for example all rectangles of particle cutoffs. Let $T_F$ be the finite sum at cutoff $F$.

Convergence in tempered distributions against every Schwartz test is equivalent to existence of finite $C,k,d$ such that for every integer $R\ge1$, every allowed cutoff and every smooth test supported in the Euclidean ball of radius $R$,
$$
 |T_F(f)|\le C(1+R)^d \max_{|\alpha|\le k}\|\partial^\alpha f\|_\infty . \tag{1}
$$
This is a family of finite tests: in this estimate clip every particle cutoff at $\lfloor R/m\rfloor$. For common scalar cutoffs necessity follows by uniform boundedness on Schwartz space. For rectangular convergence in the sense of independently summable series take boundedness over all rectangles as part of the regular convergence convention; for pure net convergence see below. Sufficiency follows by a smooth dyadic partition of unity. On each shell the sum stabilizes exactly. Bounds on the shell terms are $C_b 2^{j(d-b)}$ times a Schwartz seminorm for arbitrary $b>d$. Thus one obtains convergence even uniformly on bounded Schwartz sets and a power tail in the minimum cutoff of any chosen order.

For pure rectangular net convergence, a convergent net need not be bounded on all its early slabs. The exact version is (1) **on some final quadrant**. Indeed the closed sets $\{f:\sup_{F\ge F_0}|T_F(f)|\le b\}$ with integer $F_0,b$ cover Schwartz space. Baire gives one with interior, and subtraction and scaling give equicontinuity on that quadrant. This proves necessity in that convention as well. All fixed-cutoff functionals in this argument are assumed continuous on Schwartz space.

## A block test that avoids summing estimates over rapidities

Let $E_R$ cut the total energy at $R$. Suppose the point-field form factors define blocks
$$
 \|E_R P_p\,\Phi(0)\,P_q E_R\|\le C(1+R)^b
$$
uniformly in counts $p,q$ for each insertion, in the physical scattering norm. This is a bound on the **whole crossed kernel**, with the disconnected terms included. Then (1) holds with absolute summation over count tuples. To prove it, put energy cutoffs at each intermediate slot for the supported test and Fourier-invert $f$ in its momentum arguments. Each Fourier character inserts a unitary translation between bounded blocks. Their product bounds the vacuum matrix element, independently of the translation parameters. For $D=2(n-1)$, integration by parts with $(1-\Delta)^j$, $2j>D$, bounds $\|\widehat f\|_1$ by a constant times $R^D$ and derivatives through order $2j$. The number of tuples costs at most $(1+R/m)^{n-1}$. The same shell proof now works with absolute values on each tuple. No replacement of a principal value by its absolute kernel is legitimate or needed.

## An infinite-particle example with kinematic poles

Here is an explicit sufficient class in the antisymmetric scattering convention, one-particle measure $d\theta$. Use exterior-power kernel normalization (determinants act as exterior powers). Take crossed matrix elements given by the signed sum over pairings with same-side kernels $c_\pm\tanh((\theta-\eta)/2)$, and mixed kernel
$$
 T(\theta,\eta)=\frac{e^{i\gamma}}{2\pi i}\,{\rm pv}\coth((\theta-\eta)/2).
$$
One unpaired constant leg is allowed, as are finite sums and exterior creation or annihilation by finitely many fixed exponential rapidity polynomials. This specifies the **full** mixed prescription. The pairing identity and occurrence of crossed coth kernels are familiar from [the Ising construction, Appendix B](https://arxiv.org/pdf/1806.00269). To apply the test to a particular field its total mixed kernel, including any delta terms, must be checked.

On $[-r,r]$, $r=1+\log(1+2R/m)$, every allowed rapidity is retained. The operator $T$ splits into a compressed full-line Hilbert transform of norm at most one and a smooth remainder with convolution kernel proportional to $\coth(u/2)-2/u$. This remainder and the two same-side kernels are bounded with first and second derivatives integrable on the line. Each corresponding interval operator $K$ has singular values
$$
 s_j(K)\le C\min(r/j,r^2/j^2),\qquad j\ge1 .
$$
Indeed the operator norm is $O(r)$, while the first and second output derivatives are bounded in $L^2$ uniformly by Young's inequality. Approximation on $k$ equal intervals by constants or affine polynomials has rank $k$ or $2k$ and operator error $O(r/k)$ or $O((r/k)^2)$ by interval Poincaré estimates. Thus $\sum_j\log(1+s_j(K))=O(r)$ by splitting at $\lceil r\rceil$ and using the factorial bound on the first part.

For completeness, the pairing operator factors as pair creation exponential, exterior second quantization of $T$, and pair annihilation exponential. Expanding on wedges gives precisely the signed pairings, with $1/2$ in each antisymmetric quadratic generator. A skew kernel in two-mode normal form gives factors $1+\sigma a_i^\dagger a_j^\dagger$ of norm at most $1+\sigma$; similarly for annihilation. Finite-rank approximation and the summable tail above bound these exponentials by $\exp(O(r))$. The norm of each exterior power of $T$ is at most $\prod_j(1+s_j(K_{\rm rem}))$ by the min-max bound for contraction plus compact perturbation, or first by finite compression and then passage to the limit. An unpaired leg adds creation or annihilation of norm $O(\sqrt r)$; fixed exponential polynomials cost at most $\exp(O(r))$. The resulting bound is polynomial in $1+R$ as required. Further projection to the total-energy window cannot increase it.

The first criterion is exact; the block condition is stronger and easier to verify. Convergence alone does not prove locality or positivity of arbitrary bootstrap data. In particular the estimate here does not establish the analogous block bound for general Sinh-Gordon exponentials. See [the two-point result](https://arxiv.org/abs/2007.01740), [conditional Wightman construction](https://arxiv.org/abs/2511.10800) and [point-field discussion](https://arxiv.org/abs/2001.00538).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
