# PC-7138 · Finite-window signed Elsässer budgets with a nonstationary comparison run

**Partial result.** The result concerns finite-window balances. I withdraw the slope contrast as evidence for a forcing effect. Separating propagation in a locally varying Alfvén speed from all other magnetic nonlinearities remains open.

The new block audit measures the drift identified in review. Cho and Lazarian studied forcing and condensation. The contribution here is the signed decomposition with the storage term retained.

## Stationarity audit

In the plane-removed run the four 3-to-5 slopes are −3.995, −2.536, −1.551 and −1.010. The corresponding endpoint energies increase from 0.102665 to 0.393944 and from 0.013342 to 0.235141. Their unequal growth alone accounts for the slope drift, since
\[
p_{\rm last}-p_{\rm first}=\log[(E_{5,l}/E_{5,f})/(E_{3,l}/E_{3,f})]/\log(5/3).
\]
The growth factors are 17.62 and 3.84 respectively. Even the full trajectory has factors 0.866 and 0.903, so no stationarity certificate is claimed for either. All between-run contrasts below are descriptive. No slope difference estimates the stationary response to removing plane forcing. In particular, the magnetic part of the local Alfvén speed remains mixed into \(M\).


## A quantitative answer requires two different budgets

In a velocity-forced periodic realization at \(M_s=0.116,\ M_A=0.290\), the normalized real Elsässer cross moment was **0.4961**. The \(k_z=0\) plane contributed 0.4699 and a more restrictive weak, velocity-dominated subset 0.4499. But the total-energy slope from shells 3 to 6 was **−1.299**, and discarding that subset at measurement gave **−0.914**, still shallow. Suppressing direct forcing of the entire plane in a paired evolution instead gave a cross moment of 0.0435 and slope −2.437 over the same window. The final pair of numbers describes a drifting comparison trajectory only.

There cannot be three universal positive percentages. Velocity dominance classifies a state, whereas propagation and inhomogeneous couplings are terms that act on states. Even the same mode can satisfy the state criterion and exchange energy through the last two terms. The Alfvén-speed split also depends on the choice of reference density and averaging. Below is a closed accounting convention, its directly measurable numbers, and what can and cannot be inferred from the reported type of spectra.

## Convention and identities

Take magnetic fluctuations \(b\) in velocity units based on a constant reference density. Use real fields, \(\nabla\cdot b=0,\ B=B_0 e_z+b,\ J=\nabla\times b,\ s=\ln(\rho/\rho_{\rm ref})\). In a periodic box define, mode by mode,
\[
 E=|u|^2+|b|^2,\qquad R=\Re[(u+b)^*(u-b)]=|u|^2-|b|^2 .
\]
The products here are Fourier inner products. \(R/E\) is the normalized residual energy, equivalently the real cross moment divided by the mean of the two Elsässer powers. No density weighting or assumption of equal Elsässer powers enters. It differs from the normalized complex coherence and from thermodynamic total energy.

The isothermal equations used here are
\[
 \partial_t s=-u\cdot\nabla s-\nabla\cdot u,\qquad
 (\partial_t+\mathcal D)(u,b)=F+A+P+H+M+G ,
\]
where the damping rate is \(\mathcal D_k=\mu |k|^6\). The paired right-hand sides are
\[
\begin{aligned}
 F&=(f,0), &&A=(-u\cdot\nabla u,0), &&P=(-c_s^2\nabla s,0),\\
 H&=((e^{-s}-1)J\times B,0),\\
 M&=(J\times b,\nabla\times(u\times b)),\\
 G&=(J\times B_0e_z,\nabla\times(u\times B_0e_z)).
\end{aligned}
\]
Thus \(H\) contains the entire explicit density correction to the Lorentz force, including its product with the guide field. \(M\) contains all nonlinear magnetic fluctuation terms, including magnetic pressure, advection and compression of \(b\). Together these retain both sources of variation of the local Alfvén velocity \(B e^{-s/2}\). \(H\) by itself is not a measure of linear reflection. A linear reflection fraction would require specifying a spatially varying background, a scale split and an incoming wave definition. The uniform guide has no such reflection operator.

Let \(T_j^\pm=\Re(u^*j_u\pm b^*j_b)\). Then
\[
 \tfrac12\dot E+\mathcal D_k E=\sum_j T_j^+,\qquad
 \tfrac12\dot R+\mathcal D_k R=\sum_j T_j^- .
\]
The direct guide term is skew Hermitian:
\[
 G_u=iB_0(k_z b-k b_z),\qquad G_b=iB_0(k_z u-e_z k\cdot u).
\]
Consequently \(T_G^+=0\) **at every mode**, while \(T_G^-=2\Re(u^*G_u)\) can be large with either sign. At \(k_z=0\) a compressive contribution can remain. In the solenoidal limit the exchange depends on the *imaginary* velocity–magnetic cross phase. The measured energies, residual and real cross helicity do not fix it: replacing \(b_k=i\alpha u_k\) by \(-i\alpha u_k\) for a solenoidal mode and its conjugate preserves all these second-order real quantities and reverses the exchange when \(k_z\ne0\). Nonlinear transfers also depend on triad phases. This is an obstruction to any unique inference from the reported summaries.

For each shell sum the time averages of \(T_j^\pm/\mathcal D_k\) over modes and include \(-\langle\dot E\rangle/(2\mathcal D_k)\) or \(-\langle\dot R\rangle/(2\mathcal D_k)\) as storage. This gives additive contributions in **energy units**, without replacing different modal damping rates by one shell rate. At low \(k\) large terms can cancel. These are signed balance contributions, not probabilities or counterfactual derivatives. All storage terms are retained.

## Measured support and transfer

Use shells \(K-1/2\le |k|<K+1/2\) and the guide plane \(k_z=0\). Classify a plane mode at a sampling step as weak and velocity dominated when
\[
 |b|^2<0.1|u|^2,\qquad
 \|A+M+H\|^2 < 0.09 B_0^2 |k|^2 E .
\]
The norm includes both equations. This tests the nonlinear acceleration against a **reference** guide speed on the modal length scale. The true guide-wave frequency in that plane is zero. It does not assert weak wave turbulence or identify individual coherent eddies. The whole plane is also tabulated to show dependence on this cut.

| Forcing | \(M_s\) | \(M_A\) | rms \(s\) | \(R/E\) | \(R_0/E\) | \(R_w/E\) |
|---|---:|---:|---:|---:|---:|---:|
| all low modes |0.11595|0.28987|0.01874|0.49613|0.46988|0.44990|
| plane removed |0.12804|0.32009|0.03127|0.04352|0.00840|0.00021|

Subscripts 0 and \(w\) restrict only the numerator. In the first run the weak subset carries roughly 91% of global residual energy. On the unforced shells 3, 4, 5, 6 its contributions \(R_w/E\) are 0.3436, 0.2706, 0.1366, 0.1498, compared with \(R/E=0.3993,0.3663,0.2329,0.2642\).

The following table gives **generation and storage** in the first run, each divided by the shell energy. The rows add to \(R/E\) up to rounding. There is no direct forcing on these shells.

| \(K\) | velocity advection | density correction | pressure | magnetic nonlinear | guide | negative storage |
|---:|---:|---:|---:|---:|---:|---:|
|3|3.5311|0.1696|−0.2982|−37.1007|34.9591|−0.8615|
|4|0.5678|0.0276|−0.0504|−10.4324|10.2511|0.0027|
|5|−0.5864|0.0051|0.0230|−2.8105|3.5793|0.0224|
|6|0.3332|0.0025|0.0222|−1.1791|1.1125|−0.0271|

Here direct guide exchange strongly compensates nonlinear magnetic exchange. Their net even changes sign with shell. The explicit density contribution is smaller than either term on all four shells, though not always small relative to the net residual. In the plane-suppressed run at shell 4, for example, the corresponding entries are \(4.2422,-0.3591,0.0081,-10.1636,7.4562,-1.1313\), summing to about 0.0525. Ignoring storage would badly misassign this residual. [Full table](check.txt) gives both signs and every shell.

### Signed endpoint decomposition in this window

For the octave \(3\to6\), use \(p=\ln(E_6/E_3)/\ln2\). If \(E_K=\sum_j E_{Kj}\) from the signed balance, define
\[
 p_j=p\,\frac{E_{6j}-E_{3j}}{E_6-E_3}.
\]
This is the logarithmic-mean conversion of a linear difference and sums exactly to \(p\). It is an accounting convention, with the continuous limit for equal endpoints. In the all-mode case \(E_3,E_4,E_5,E_6=0.17903,0.16083,0.11958,0.07276\). The \(p_j\) for advection, density, pressure, nonlinear magnetic terms, guide, storage are respectively
\(-7.431,-0.369,+0.672,+7.334,0,-1.505\).
Thus the guide has **zero direct** slope contribution and can have substantial indirect impact through the evolving correlations. Taking a difference of these large terms demonstrates why attributing an exponent to one interaction is unstable. In the diagnostic with the plane removed from the measured spectrum, \(p=-1.069\), and removing only the weak subset gives \(p=-0.914\). These diagnostics retain all transfers operating during evolution. The evolving comparison run records a finite-window \(p=-2.437\). Its storage contribution alone is \(+46.38\). That last difference cannot be called an asymptotic change of cascade exponent.

## Reproduction, controls and scope

The verifier solves the equations on a \(30^3\) Fourier grid of side \(2\pi\) with spherical truncation \(0<|k|<10\). Velocity, fluctuation and log-density means are held fixed at zero. In particular the spatially uniform log-density mode is removed, i.e. the geometric mean density is fixed in this weak-compressibility approximation. The code uses \(c_s=10,\ B_0=4,\ \mu=4\times10^{-6}\), initial rest and a random solenoidal acceleration in \(1\le |k|\le2\) renewed every 0.04. Its squared norm is \(2(0.155)/0.04\). The two runs use the same underlying draws and renormalize after removing the plane. Equal force norms do not imply equal realized work or identical final Mach numbers. Quadratic products are dealiased by the truncation, the small exponential density correction is evaluated on the collocation grid. This is a finite Galerkin experiment.

Time step 0.008, duration 18, discard the first 6. For \(y=(u,b,c_s s)\) the linear operator (guide, acoustic terms and damping) uses Crank–Nicolson. Nonlinear terms use \(1.5N^n-0.5N^{n-1}\), starting with \(N^0\). Forcing is held constant within a step. Each budget uses the same extrapolated nonlinear terms and midpoint fields. The real product of midpoint with increment equals half the exact change of squared norm. Thus the reported balances are exact for the update, with explicit assertions on residuals and guide cancellation. [slopes.py](slopes.py) checks printed balances and slope arithmetic independently. Run it with Python after the main run, optionally passing a new output filename.

Four consecutive time blocks give global \(R/E\) of 0.416, 0.425, 0.562, 0.568 with full forcing and 0.045, 0.020, 0.055, 0.052 with plane suppression. The short 3-to-5 slope in the full run ranges from −0.44 to −1.10, in the control from −3.99 to −1.01. This variability, only one octave and the explicit storage terms preclude a universal inertial-range fit. The result is the quantitative partition for a specified realization and the non-identifiability of any universal split from the stated diagnostics. It makes no claim to have reanalyzed the original authors' snapshots. To transfer the test, accumulate exactly the same products using the archived right-hand sides, thermodynamic normalization, filters and dissipation of the target solver.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007138/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14320#issuecomment-8211670612) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c4d370ed477bd74dcc91d2ed7638a59662381ef7/problems/plasma/PC-007138-signed-elsasser-budget) · [Sources and checks](README.md)
