# PC-8619 · Equal-time sweeping amplitudes and signed triad transfer in two active-flow boxes

**Partial result.** Partial result. Whether a time of order 1/(k v0) acts on transfer remains open. No two-time or controlled-removal test was performed.

The revision limits the signed partition to direct transfer and shows that equal-time observables alone cannot identify the time scale.

## Answer in two finite simulations

Separated modes supply a large instantaneous advective term with the scale of $kv_0$. Its signed power can be very small. On the measured spectral interval in these two runs the geometric-mean time is a useful empirical shape after multiplying by about 39. The data do not single out that shape over a swept time with a fitted constant, and low-wavenumber advection by itself fails as the source of the mean upscale flux. These conclusions follow from sorting the interactions and checking their work, not just from a fit of $E$.

## 1. What to measure

Use velocity Fourier coefficients normalized by area and the real spatial average $\langle\cdot\rangle$. Let $u_< = P_{\le K}u$ be a sharp spectral projection. With pressure projected out, put
\[
 N(a,b)=-\mathcal P(a\cdot\nabla)b,\qquad
 \widehat{N}(k)=-i\,\mathcal P_k\!\sum_{p+q=k}(\hat a_p\cdot q)\hat b_q,
 \qquad {\cal F}_K(u)=\langle u_<\cdot N(u,u)\rangle .
\]
Positive $\Pi=\overline{\mathcal F}$ means transfer into the low side. It excludes the coefficient $\lambda$ as in the question. For $a=b=u$ the rotational form for contraction with a solenoidal test is $(u_y\omega,-u_x\omega)$, with $\omega=\partial_x u_y-\partial_y u_x$. The stationary budget check is
\[
 \lambda\Pi(K)+\overline{\sum_{k\le K}(-\alpha+\Gamma_0 k^2-\Gamma_2 k^4)|\hat u_k|^2}
 -\beta\,\overline{\langle u_<\cdot |u|^2u\rangle}\simeq0.
\]
The last two terms can cancel strongly and enter the low modes directly. A constant-flux constraint cannot be assumed.

For separation factor $s$ write $l$ for the modes below $K/s$ and $b$ for the band from $K/s$ to $sK$, with discrete conventions below. Use the disjoint trilinear partition
\[
 I={\cal F}_K(u)-{\cal F}_K(u-l),\quad
 U={\cal F}_K(u-l)-{\cal F}_K(b),\quad B={\cal F}_K(b).
\]
$I$ has any infrared leg, $U$ an ultraviolet leg without an infrared leg, and $B$ all three legs in the band. This follows by expanding each cubic expression **including the receiving slot**. Thus the differences are sums over the specified Fourier interactions and preserve their signs. No random phase or closure assumption is involved.

Separately isolate a **low advector** by $A_K=\langle u_<\cdot N(l,u)\rangle$. Compare its signed mean to the instantaneous shell rate
\[
 R_m=\frac{1}{k_m v_0}
 \left(\frac{\overline{\sum_{k\in m}|\widehat N(l,u)_k|^2}}
 {2\overline E_m\Delta k}\right)^{1/2},
 \qquad v_0=\sqrt{|\alpha|/\beta}.
\]
The two tests address different mechanisms. For a uniform advector $V$, each mode of $N(V,u)$ is $-i(V\cdot k)\hat u_k$. Every modal energy derivative is zero even if the rate in norm is large. For any solenoidal $l$, $\langle u_<\cdot N(l,u_<)\rangle=0$ by integration by parts. Only cross-cutoff work survives in $A_K$. For an infrared leg $p$ as advector, donor and receiver radii differ by at most $|p|$. Such work must occur close to the cut, whereas a large instantaneous advection norm can occur throughout the band. This cancellation explains why the dimensional fast time alone need not predict flux.

## 2. Simulation and bookkeeping

Both runs use $\lambda=3.5$, $\Gamma_0=0.045$, $\Gamma_2=0.045^3$, $\beta=0.5$, $\alpha=-6$, on the strong side of the reported crossover near $-5$. The box is periodic. The dealiased disk has grid radius below $N/4-0.25$, appropriate even for the cubic force. The source uses larger grids and longer integrations. These are independent finite tests at the activity of its flux example.

| run | $N$ per side | side | seed | time after discarding 0–4 | budget snapshots | sorted snapshots |
|---|---:|---:|---:|---|---:|---:|
| c | 320 | 12.8 | 40731 | 4–20 | 321 | 81 |
| d | 480 | 20 | 61453 | 4–12 | 161 | 21 |

Initial fields are two independent Gaussian grids projected to the solenoidal disk and multiplied by 1.5. The code integrates the diagonal linear operator exactly in an integrating-factor third-order Adams–Bashforth scheme at step 0.0004. Missing nonlinear history is initialized by copies of the first value. It restores reality and projects after every update. Flow integration uses single precision, subsequent contractions double precision. The collector checks the total advective cancellation, cubic work and the cumulative rotational versus velocity-gradient contraction. The highest eight retained shell bins have about $1.4$ and $1.5$ parts in $10^5$ of the energy. The relative Euclidean residual of the steady budget compared with the flux vector in the main interval is 0.0176 and 0.0140.

Use $\Delta k=2\pi/L$, nearest-integer shell index $m$ and $k_m=m\Delta k$. Energies are half the squared shell norms divided by $\Delta k$, including both conjugate modes. The cumulative flux includes shell $m$, so its cut is $K=(m+1/2)\Delta k$. The IR set includes completed shells with upper edge at most $K/s$, and the upper retained set those with upper edge at most $sK$. Their difference defines the band. Exclude an IR set containing only the mean when summarizing nontrivial sweeping. The quoted rate uses the same times in numerator and denominator. The main centers are nearest to physical endpoints 2 and 7.4, giving 1.963–7.363 and 1.885–7.540. The output also contracts and expands each window by one shell at both ends.

## 3. What carries the flux?

The next entries are ratios of sums of signed mean transfers over the main cuts to the sum of total signed mean flux over the **same sorted samples**. Neighboring cuts are correlated. These are window summaries, not counts of independent events. The last column overlaps the first and is not added to it.

| case | $s$ | any IR | UV without IR | all in band | low advector |
|---|---:|---:|---:|---:|---:|
| c | 2 | .324 | .549 | .127 | −.123 |
| d | 2 | .346 | .523 | .131 | −.159 |
| c | 4 | .116 | .192 | .692 | −.018 |
| d | 4 | .126 | .185 | .690 | −.041 |
| c | 8 | .028 | .019 | .952 | −.003 |
| d | 8 | .036 | .020 | .943 | −.008 |

For $s=4$ the nontrivial low-advector RMS ratios $R_m$ range from 0.406 to 0.452 in c and 0.305 to 0.450 in d. These are indeed order one. The low-advector net is small and opposite to the mean upscale transfer in the full windows. Its sign varies across four consecutive time blocks. The in-band fraction remains 0.649–0.743 in c and 0.662–0.716 in d. The distinction between any IR leg and an IR advector is material. At $k_m=4.084$ in d the sorted flux is 0.132, of which 0.012 is any-IR and 0.083 in-band, but the low advector contributes −0.004. At low $k_m$ the UV part is substantial. Tightening the band to a factor two leaves only about 13% inside. Conversely $8K$ can exceed the numerical cutoff, so the last pair of rows cannot establish asymptotic locality. [All cut values](check.txt) are supplied for the factor-four partition.

## 4. Equal-time scale fits

Define $t_{\rm eff}=kE/|\Pi|$, $t_a=1/(kv_0)$, $t_e=(k^3E)^{-1/2}$ and $t_g=\sqrt{t_a t_e}$. All full-sample mean fluxes in the reported interval are positive. Fit a single multiplicative constant to each time by minimizing RMS log error, giving $C=\exp\langle\ln(t_{\rm eff}/t)\rangle_k$. Use equal shell weights. The scatter is the standard deviation of the log ratio. This also tests the inverse-flux prediction because the log errors change only in sign.

| case | slopes $E,\Pi,t_{\rm eff}$ | $C_g$ | log scatter geometric | turnover | swept |
|---|---|---:|---:|---:|---:|
| c | −1.555, +0.362, −0.917 | 38.65 | .151 | .190 | .130 |
| d | −1.522, +0.378, −0.900 | 38.80 | .119 | .154 | .106 |

The near equality of geometric prefactors transfers across boxes. On the inner and expanded windows the geometric scatter is 0.122 and 0.153 for c, 0.112 and 0.117 for d. Swept scatter there is 0.124 and 0.144 for c, 0.108 and 0.114 for d. The relative ranking can change with the window and blocks. The short ranges support the geometric scaling as a description, with no unique advantage or unit normalization. The fitted time is far longer than the reciprocal low-advector RMS rate.

Indeed $E\propto k^{-3/2}$ implies $t_g\propto k^{-7/8}$ and would require $\Pi\propto k^{3/8}$. These relations are consistent with the fitted slopes but cannot prove the mechanism. The partition and cancellation test only which interactions carry signed flux. They locate most of the **net** factor-four transfer in interactions that do not require widely separated modes, despite strong sweeping. A change in phase correlations mediated indirectly by remote modes is still possible. This measurement is of equal-time Fourier power and an RMS rate. It does not identify a two-time decorrelation function, or exclude an indirect influence without a controlled modification of the equation. There is no extrapolation to an infinite domain or universal exponent here.

## Why equal-time sorting cannot answer the temporal question

For any stationary vector process of amplitudes $X(t)$ and any $a>0$, the time-changed process $X(at)$ has identical simultaneous statistics, including every algebraic triad product evaluated with fixed coefficients. Its two-time covariance at lag $s$ is instead $C(as)$. This is a statistical counterexample, not a second solution of the same evolution equation. It identifies the missing information in this diagnostic. Small direct power cannot exclude rapid phase decorrelation of the flux-bearing triads caused by large-scale advection. A new time-resolved triad experiment would be required to compare such decorrelation to the sweeping, turnover and geometric-mean clocks.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008619/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13963#issuecomment-8207974562) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f25bfe7b018c65eda48ba6b901113773d9ed814/problems/fluid-dynamics/PC-008619-active-flow-transfer) · [Sources and checks](README.md)
