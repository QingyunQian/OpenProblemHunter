# PC-12233 · Centering sensitivity of Fourier amplitude decay across eight fixed-duration runs

**Partial result.** Finite-box description only. The high-Reynolds-number mechanism and a predictive slow-regime law remain open.

Eight runs at the same duration now give between-seed uncertainty, censoring counts and within-seed centering contrasts.

### 1. Radial projection in Fourier space

Let \(z=u_{\bf k}\), \(A=|z|\), \(a=A-\langle A\rangle\), \(C=\langle a(0)a(t)\rangle\). Use differentiable stationary statistics with the indicated second moments, as in a resolved viscous simulation. At nonzero \(A\) define \(R_z(b)=\operatorname{Re}(z^\ast\cdot b)/A\). For modes beyond the forcing band,
\[
\dot A=\sum_{\bf p}T_{\bf p}-\nu k^2 A,\qquad
T_{\bf p}=R_z[-i({\bf k}\cdot u_{\bf p})u_{{\bf k}-{\bf p}}].
\tag{1}
\]
Here \(u_{\bf p}\cdot{\bf p}=0\) was used. A pressure gradient projects to zero because \(z^\ast\cdot{\bf k}=0\). Incompressibility affects all velocities inside the triads, so this statement concerns only the instantaneous direct projection. Any spatially uniform velocity multiplies \(z\) by a purely imaginary scalar in the derivative, giving \(T_0=0\). In contrast a large but nonconstant advecting mode couples **different Fourier coefficients**. Their relative phases need not agree. There is an explicit factor \(k\), even when \(|{\bf p}|\ll k\). The identity holds almost everywhere if isolated amplitude zeros occur.

Taking the covariance with a delayed amplitude makes (1) measurable. Set \(G=\dot A\). Stationarity gives
\[
C'(t)=\langle a(0)G(t)\rangle=-\langle G(0)a(t)\rangle,\qquad
C''(t)=-\langle G(0)G(t)\rangle .
\]
In particular
\[
\frac{C(t)}{C(0)}
=\exp[-\Omega_k^2 t^2/2+o(t^2)],
\qquad
\Omega_k^2=\frac{\langle G^2\rangle}{C(0)} .
\tag{2}
\]
This is the leading Gaussian regime. A full Gaussian over a finite interval needs approximately constant logarithmic curvature. The effective speed \(\Omega_k/k\) is measurable. If the large-scale triad contribution to \(\langle G^2\rangle\) dominates and its normalized covariance divided by \(k^2\) varies weakly with shell, the characteristic time is proportional to \(k^{-1}\). This is an explicit condition on coupled modes, not a random translation.

For a set of advectors \(B\) write \(T_B=\sum_{{\bf p}\in B}T_{\bf p}\), and define its signed contribution
\[
H_B(t)=
\frac{\langle T_B(0)a(t)\rangle-\langle a(0)T_B(t)\rangle}{2C(t)} .
\tag{3}
\]
On positive-covariance intervals the sum is exactly the decay rate \(H=-C'/C\). The linear viscous term cancels in this **antisymmetrized** expression because its cross-correlation is even. Viscosity still controls the trajectory and the one-sided budget. The initial share of \(H'\) in a band is \(\langle T_B G\rangle/\langle G^2\rangle\), including all cross terms. Thus a band contribution can exceed unity or be negative.

### 2. Why the decay slows

The explanation can be tested on the forces in (1), with no reliance on phase decorrelation. Define the symmetrized transfer-rate covariance and its total
\[
K_B(t)=\frac12\langle T_B(0)G(t)+G(0)T_B(t)\rangle,\qquad
K=\sum_B K_B=\langle G(0)G(t)\rangle.
\]
The equality uses cancellation of the two viscous cross terms. By stationarity
\[
(H_B C)'=K_B,\qquad H'=\frac{K}{C}+H^2,\qquad
C(t)=C(0)-\int_0^t(t-s)K(s)\,ds .
\tag{4}
\]
A positive short correlation of the radial transfer starts the quadratic loss. A transfer of amplitude out of a mode cannot continue in the same direction indefinitely in a stationary state. If \(C'\) relaxes to zero, \(\int_0^\infty K=0\), so a negative lobe is required. It has a specific job. Only when \(K\) falls *below* \(-H^2 C\) does \(H\) start to decrease. Thus the measured minimum of the signed log slope is generally later than the first sign change in transfer correlation. A subsequent window with \(K/C\simeq-\gamma_k^2\) and \(H\simeq\gamma_k>0\) produces an exponential. For example, a sustained proportionality \(K=-\gamma_k^2 C\) gives the two solutions \(e^{\pm\gamma_k t}\), of which bounded decay selects the negative sign if the condition persists to infinity. More generally, if the directly projected transfer rates in (3) sum to a constant within \(\epsilon\) over a finite window starting at \(t_0\), the error in \(\log[C(t)/C(t_0)] +\gamma_k(t-t_0)\) is at most \(\epsilon|t-t_0|\). This latter finite-window criterion is used below. There is no requirement of an exponential at arbitrarily long delay.

The scaling prediction is particularly simple in \(q=kt\). Write
\[
D_{B,k}(q)=K_B(t)/(k^2 C(0)),\quad
Y_k(q)=\sum_B\int_0^q D_{B,k}(v)\,dv,\quad
\rho_k(q)=1-\int_0^qY_k(v)\,dv .
\]
Then \(H/k=Y_k/\rho_k\). The first zero of \(\rho_k\sum_B D_{B,k}+Y_k^2\) from positive to negative gives \(kt_c\). Given the transfer correlations as inputs this reconstructs the sign change, turnover and late rate from **which advecting modes** supply the short transfer and its anticorrelation. When the normalized transfer lobes move little in \(q\), \(t_c\) scales as \(1/k\). The remaining ratio \(Y_k/\rho_k\) in a later window need not be shell independent. The early collapse and loss of collapse at later times therefore do not imply a \(k^2t\) law for the modulus, as one might infer for the complex velocity from a sweeping theory.

An alternative explanation would be a slowly fluctuating amplitude common to the entire shell. This possibility can be tested without fitting a second decay. In each shell set \(b=\overline{a_{\bf k}}\), \(d_{\bf k}=a_{\bf k}-b\), where the bar averages directions. Because \(\bar d=0\) at every time, exactly
\[
C(t)=\langle b(0)b(t)\rangle+
\langle\overline{d_{\bf k}(0)d_{\bf k}(t)}\rangle.
\tag{5}
\]
This decomposition also tests whether the slower signal persists in directional fluctuations.


### 3. Reference-time and direction means

Use the same $32^3$ periodic calculation in pooled.py, with $\nu=0.06$, step 0.01, sampling interval 0.02 and warmup 12. At each **exact** squared radius $s$ take a joint mean $\mu_s$ over times and one representative of each conjugate mode. The omitted conjugates have equal amplitude. Pool products of $A_i(t)-\mu_{s_i}$ and $A_i(t+\tau)-\mu_{s_i}$ over all available pairs and modes with $|\sqrt{s_i}-k|<0.5$. The fits are negative slopes of log normalized covariance versus time, equally weighted over lags in $6\le k\tau<8$. A rate is recorded only when every covariance ratio in its window reaches 0.025. For eight independent pseudorandom seeds (12233, 777, 31, 808, 121, 983, 704, 77), all at $T=40$, the following entries give the mean ± **between-run standard error** (sample standard deviation divided by the square root of the retained count). The paired difference subtracts the pooled rate from the individually centered rate on each eligible seed. No Fourier mode or time lag is treated as an independent replicate.

|k|pooled|retained|paired difference|pairs|
|---:|---:|---:|---:|---:|
|4|0.705 ± 0.214|7|0.484 ± 0.082|3|
|5|1.212 ± 0.242|8|0.465 ± 0.094|6|
|6|1.267 ± 0.111|8|0.506 ± 0.089|8|
|7|1.345 ± 0.092|8|0.418 ± 0.054|8|
|8|1.306 ± 0.088|8|0.335 ± 0.038|8|
|9|1.312 ± 0.059|8|0.289 ± 0.024|8|

Rates at $k=4,5$ involving missing runs are conditional summaries. For example the reported pooled rates at 4 range from −0.089 to 1.696. I withdraw the interpretation of the previous two-seed comparison and the value 1.237 as a reproducible property of the box. The reviewer's longer rerun and the scatter here preclude that precision. No ordering by seed or by wave number is claimed.

For $k=6$ through 9 the paired differences are positive in every run. This observation uses the four shells from the same simulations, so they are dependent. For scale, an exact two-sided sign test for a single shell under independent equiprobable signs gives $2/2^8=0.0078125$ for eight concordant signs. A union bound over six possible shell tests gives 0.046875 for at least one such all-eight sign pattern under those nulls (an incomplete shell cannot produce an all-eight pattern). This calculation assumes independent seed draws, a fixed window, the stated censoring rule, and unbiased signs under the null for eligible pairs. It is exploratory and does not correct for other choices made in the history of the project. The conclusion retained is sensitivity to the centering convention in this finite box.

At lag zero the variance excess from pooling is exactly the average squared displacement of the individual mode means from the pooled means. Within-mode residuals sum to zero there. At positive lag the truncated sums need not vanish, so the code recomputes the full covariance in each convention. These identities do not yield the transfer correlations without dynamic input.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14262#issuecomment-8229388152) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/fluid-dynamics/PC-012233-amplitude-memory) · [Sources and checks](README.md)
