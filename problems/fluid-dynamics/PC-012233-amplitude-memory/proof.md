# Radial transfer and the crossover of Fourier velocity magnitudes

## Nonuniform advection and the reversal of radial transfer

The initial decorrelation comes from triads that change the **length** of a Fourier velocity vector. The same advecting band produces a strong negative lobe in the delayed covariance of the amplitude rates. This brakes the initial loss, leaving a much smaller, approximately proportional transfer over a finite range of later delays. The result below separates the contributions without fitting any Fourier phases. It gives exact criteria for the crossover and a numerical test in two forced three-dimensional flows. The late rate depends on the flow.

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
Then \(H/k=Y_k/\rho_k\). The first zero of \(\rho_k\sum_B D_{B,k}+Y_k^2\) from positive to negative gives \(kt_c\). This predicts the sign change, turnover and late rate from **which advecting modes** supply the short transfer and its anticorrelation. When the normalized transfer lobes move little in \(q\), \(t_c\) scales as \(1/k\). The remaining ratio \(Y_k/\rho_k\) in a later window need not be shell independent. The early collapse and loss of collapse at later times therefore do not imply a \(k^2t\) law for the modulus, as one might infer for the complex velocity from a sweeping theory.

An alternative explanation would be a slowly fluctuating amplitude common to the entire shell. This possibility can be tested without fitting a second decay. In each shell set \(b=\overline{a_{\bf k}}\), \(d_{\bf k}=a_{\bf k}-b\), where the bar averages directions. Because \(\bar d=0\) at every time, exactly
\[
C(t)=\langle b(0)b(t)\rangle+
\langle\overline{d_{\bf k}(0)d_{\bf k}(t)}\rangle.
\tag{5}
\]
This decomposition also tests whether the slower signal persists in directional fluctuations.

### 3. Direct three-dimensional test

The verifier evolves the forced viscous equations on a \(2\pi\) cube using a \(32^3\) real grid, transverse projection, spherical de-aliasing \(0<3|{\bf k}|<32\), rotational-form nonlinearity and two-step Adams–Bashforth time stepping after an Euler start. Negative damping on \(0<|{\bf p}|\le2\) supplies unit mean power per unit mass, normalized at every step. Start from projected isotropic random low-mode data, spin up for 12 units, then sample at twice the step. The main case has \(\nu=0.06\), step 0.01 and sample duration 40. The four consecutive block mean dissipations are 0.991, 0.998, 0.990 and 1.007. The check is a stationary finite-box approximation with cubic lattice symmetries, not a high-Reynolds-number extrapolation.

Each printed shell has radial half-width 0.5 and counts only one of each conjugate pair. Subtract a temporal mean for each coefficient separately so variation of the spectrum within a finite bin does not appear as nondecaying covariance. The instantaneous projected transfer is computed in two ways. For the total, \(u\times\omega\) and the advective form differ only by a gradient. For the low band, explicitly transform \(-u_{\le2}\cdot\nabla u\), with the remaining advectors obtained by subtraction. The largest discrepancy from dropping the gradient and the largest radial budget residual are both below \(10^{-15}\) in the main run. The antisymmetrized rate in (3) can also be compared with a centered difference of the measured covariance. The maximum absolute difference after division by shell radius is below 0.009 for all six shells. In the tabulations the radial budget uses directly measured transfers. The \(D\)'s in the quick analysis use numerical differentiation of their printed antisymmetric correlations, not a second numerical derivative of \(C\).

| \(k\) | \(\Omega_k/k\) | low-band curvature share | \(kt\) at first sampled negative \(K\) | \(kt_c\) | peak \(H/k\) | low-band share of return lobe |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.804 | 0.956 | 1.12 | 1.68 | 0.632 | 0.973 |
| 5 | 0.785 | 0.943 | 1.10 | 1.50 | 0.559 | 0.934 |
| 6 | 0.748 | 0.922 | 1.08 | 1.44 | 0.484 | 0.901 |
| 7 | 0.701 | 0.911 | 1.12 | 1.40 | 0.429 | 0.916 |
| 8 | 0.665 | 0.903 | 1.28 | 1.44 | 0.387 | 0.922 |
| 9 | 0.635 | 0.898 | 1.26 | 1.44 | 0.348 | 0.895 |

Here \(t_c\) maximizes \(H\) in \(0<kt<3\), and the final column is the ratio of signed sums of \(D_{\le2}\) and total \(D\) between that maximum and \(kt=6\). The slopes turn over at similar \(kt\), although the prefactors vary appreciably as the cutoff is approached. Crucially, the **same band of nonuniform advectors** supplies most of the anticorrelation as well as most of the initial curvature.

For a later test take \(6\le kt<8\). The entries are dimensionless rates except for the last column, the largest residual of a straight-line fit to \(\log\rho\) on the stated interval.

| \(k\) | mean \(H/k\) | standard deviation over lags | low-band contribution | fitted \(\gamma_k/k\) | max log residual |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.283 | 0.023 | 0.215 | 0.286 | 0.0129 |
| 5 | 0.190 | 0.006 | 0.184 | 0.188 | 0.0035 |
| 6 | 0.169 | 0.006 | 0.160 | 0.169 | 0.0037 |
| 7 | 0.156 | 0.009 | 0.134 | 0.155 | 0.0043 |
| 8 | 0.133 | 0.008 | 0.090 | 0.132 | 0.0037 |
| 9 | 0.130 | 0.001 | 0.100 | 0.130 | 0.0004 |

For \(k=5\) through 9 the late fitted rates in simulation time thus range roughly from 0.94 to 1.17. Compare the different rates in \(4\le kt<6\) printed in the quick analysis. A perfect exponential across both intervals is not required by the test or seen in all shells. In \(6\le kt<8\) the mean share in (5) from the common shell signal has magnitude below 0.15 in all shells. A positive slow shell background cannot account for the observed tail by itself. The much larger signal resides in angular contrasts.

### 4. Robust and nonuniversal aspects

A second calculation changes the starting field, viscosity to 0.05, step to 0.008 and duration to 32. Its mean dissipation is 0.996. Across the six shells the low-band curvature share is 0.860–0.933, and the first sampled negative transfer covariance occurs at \(kt=1.024\)–1.152. For shells 5–9 the first rate peaks occur at \(kt=1.44\)–1.68. For shells 6–9, on \(4\le kt<6\), the maximum log-fit residuals are below 0.005 and the fitted rates divided by radius range from 0.235 to 0.328. At later lags the rates drift. In particular shell 4 reaches *negative* connected covariance. No logarithm of a negative covariance is used in the fits. Ratios close to zeros are unstable. The scripts skip individual samples with \(|C/C(0)|<0.002\) and omit fits when any tabulated value in a window is below 0.025.

Thus a change in sign of the **radial transfers produced by spatially varying low modes**, in the sense of their delayed covariance with the total amplitude rate, accounts for both the early loss and the reduction in decay rate in these NS runs. A delayed near-constant fractional transfer accounts for the finite exponential windows. The characteristic inverse-wavenumber time is set by the normalized transfer lobes, while the late rate uses their much smaller signed residual and is more sensitive to the flow. This is a band-resolved mechanism with cross terms, not an assertion that removing one band would leave every other statistic fixed.

The calculation tests the budget independently of the cited simulations. It does not determine the band shares in their unpublished trajectories. A larger-box test would falsify the proposed low-band dominance if the normalized curvature and the negative lobe were instead supplied by local triads, or if their turnover were fixed in a different lag variable. Equations (1)–(5) would still apply and would locate that alternative mechanism.
