# A two-shell, finite-strength response convention

**Partial result.** In the Newtonian limit I extract the response of a homogeneous fluid sphere to a point companion by projecting the full angular tide and the induced surface field. The inferred deformability agrees with R^5/2 in G=1 units across shell pairs. I quantify the drift of this estimate under an extra radial term and exhibit contamination invisible to the third shell.

Use two nonspinning fluid stars with distinct smooth density maxima, undisturbed isolated spherical reference models, and a vacuum annulus around the star of interest. Use the electric quadrupole and a quasi-static weak-tide calibration. A response beyond linear order needs a subtraction convention. Here is one defined entirely by geometric measurements, with a residual to test its usefulness. It need not give an equation-of-state constant at finite strength.

## Relational measurement

Follow the unique spatial maximum of rest density in the fluid rest spaces (vanishing projected gradient and negative spatial Hessian). Require a smooth timelike locus and use its proper time from a specified maximum of an initial radial pulsation or a marked initial event. Alternatively compare at the first upward crossing of a specified fitted forcing norm below. Transport an orthonormal triad without rotation along the locus. For each reading send unit spacelike geodesics orthogonal to its tangent in directions $n$ of the triad. Parallel transport the tangent $u$ and a unit screen pair initially tangent to the unit sphere of directions. Stop at two fixed proper distances $\ell_1,\ell_2$, chosen from the isolated model. Require a normal tube without caustics, with both screens outside the matter, not containing the companion. These are explicit data quality conditions. The screens need not lie on a simulation time slice.

At each endpoint form the trace-free two-dimensional part of $C(e_A,u,e_B,u)$ in the transported screen. Pull it back in the **initial orthonormal** angular frame, not with the deformed Jacobi area element. Project against the five electric tensor harmonics
$$Y^m_{AB}=(D_A D_B Y_{2m})^{\rm TF}$$
on the round direction sphere. Use real harmonics and divide each inner product by the corresponding squared harmonic norm. Call the five coefficients $b_{im}$. Geodesics, transport, the curvature and the initial sphere measure all commute with diffeomorphisms of the supplied data. Changing the initial triad rotates both vectors by the same orthogonal spin-two matrix. Thus their contractions are scalars.

## Calibration and subtraction

Label each distance by the reference isolated areal radius $r_i$ there. With $M$ the isolated mass define $X=r/M-1$ and two vacuum lapse profiles
$$A(r)=M^2(X^2-1),\qquad
B(r)=-15 M^{-3}(X^2-1)\int_X^\infty (y^2-1)^{-3}dy.$$
They solve the static quadrupole equation
$$(X^2-1)H''+2XH'-[6+4/(X^2-1)]H=0.$$
The first follows by substitution, the second by reduction of order. Thus $A\sim r^2$, $B\sim-3/r^3$ and $B/A$ is strictly increasing outside $2M$. Use the static even-parity Regge–Wheeler convention $-g_{tt}=(1-2M/r)(1+\sum H_m Y_{2m})$. The equation above is the Schwarzschild vacuum tidal equation used in the Love-number calculation, with the growing solution chosen polynomial and no decaying admixture. The normalizations fix the external and mass-moment conventions $H_m=A E_m+B Q_m$.

At **any** forcing define $(\widehat E_m,\widehat Q_m)$ by fitting $2r_i^2 b_{im}$ to these two columns. The isolated screen signal is zero. The determinant is nonzero at distinct radii by the strict ratio test. This projects out the applied growing vacuum profile exactly. Report
$$\lambda_{\rm scr}=-\frac{\widehat E\cdot\widehat Q}{\widehat E\cdot\widehat E},\qquad
Q_{\rm lag}=\|\widehat Q+\lambda_{\rm scr}\widehat E\|$$
at nonzero fitted forcing. As a necessary preparation control for a companion-induced response, use a sequence with the same baryon mass, entropy profile and vanishing free stellar oscillations in the distant past, incoming tide due only to the companion and no independent incoming waves. In a numerical control subtract the same-time isolated evolution in the matched triad if small free initial disturbances are present. Without preparation control a free mode can imitate an induced moment. For the finite convention nonlinear vacuum interactions are included in the projected residual after the specified growing-field subtraction; this is not an invariant separation into all nonlinear source multipoles.

## Why the calibration works

Use the curvature sign such that in the static vacuum the electric tensor is $N^{-1}{}^{(3)}\nabla_i\nabla_j N$, $N=\sqrt{-g_{tt}}$. In the static polar gauge the angular spatial metric is conformally round and the radial-angular terms vanish. The radial connection contribution to the angular Hessian is pure trace. Hence its trace-free perturbation in an orthonormal frame is $(2r^2)^{-1}\sum H_m Y^m_{AB}$. Moving the sampled point on the spherical background contributes no first-order screen shear: the background is transversely isotropic, with zero radial-transverse components. An infinitesimal screen tilt therefore contributes only at second order. A first-order observer boost couples to the background magnetic Weyl tensor, which vanishes. Parallel transport in the static reference gives the static observer and radial screen. These facts justify evaluating the gauge calculation on the perturbed relational screens. Consequently for an adiabatic spherical-star sequence with $Q=-\lambda E+o(\|E\|)$ one gets $\lambda_{\rm scr}\to\lambda$ as long as nonstatic corrections are $o(\|E\|)$ and the reference inverse stays bounded.

For extraction interpolate the four-metric and curvature at converged resolutions, integrate the geodesic and transport ODEs, refine angular quadrature and repeat with a third radius. The third-shell discrepancy from the fitted profile measures leakage of other radial behavior. The Euclidean coefficient error is bounded by the reciprocal smallest singular value of the two-column matrix times the data error in consistent dimensionless units. A nearly singular fit or a closing vacuum gap invalidates an individual-body interpretation. This is a constructive extraction prescription, without a claim to have analyzed a particular waveform.

## Test on a weak-field fluid solution

Take $G=c=1$ and the leading instantaneous weak-field metric $g_{00}=-(1+2U)$, $g_{ij}=(1-2U)\delta_{ij}$. Work to first order in the external forcing, neglect retardation, orbital velocities and higher post-Newtonian orders. For the homogeneous sphere of radius $R$ and mass $M$, use the **pressure** maximum as the marked center since the density is constant. In a freely falling frame remove the companion monopole and acceleration. The remaining perturbations start at degree two and leave the center stationary to first order. At this order in weak gravity the screens are Euclidean and the outside electric curvature is the Hessian of $U$. Corrections from metric transport multiply a first-order gravitational field by an additional potential. The isolated monopole has zero transverse shear.

Place a point companion $m$ at distance $D$ on the axis. Its surface coefficients are $u_l=-m R^l/D^{l+1}$ multiplying $P_l(\mu)$, $\mu=\cos\theta$. The field of a surface displacement $\zeta_l P_l$ is obtained by the Newton kernel expansion for a sheet of density $\rho\zeta_l P_l$. At $r\ge R$ it is
$$v_l(r)=-\frac{4\pi\rho R}{2l+1}\zeta_l(R/r)^{l+1}.$$
The pressure-free surface must be equipotential, so $g_s\zeta_l+u_l+v_l(R)=0$ with $g_s=M/R^2=4\pi\rho R/3$. This gives $v_l(R)/u_l=3/(2l-2)$ for $l\ge2$. In particular the usual Newtonian apsidal constant is half the quadrupolar ratio, $k_2=3/4$, in the convention of [Yip and Leung](https://arxiv.org/abs/1709.02469). Since $H=2\delta U$ here, $E=-2m/D^3,\ Q=mR^5/D^3$ in the $P_2$ basis. The predicted response is $\lambda=R^5/2$. The Newtonian columns are $r^2,-3/r^3$.

The new check starts from the full companion potential $-m/\sqrt{D^2+r^2-2rD\mu}$. The difference of the two transverse Hessian entries equals
$$T=(1-\mu^2)\partial_\mu^2 U/r^2.$$
It includes the exact point potential derivative and the induced multipoles up to degree 18 computed from the surface equation. For $P_2$ the corresponding tensor difference is $Z=3(1-\mu^2)$. Integrate $2r^2\int TZ\,d\mu/\int Z^2\,d\mu$. Tensor orthogonality (associated Legendre order two) annihilates every omitted higher harmonic in the exact projection. The script varies the angular order, forcing and radii. It also tests a nonresponding monopole with the same companion. These are checks of the weak-field limit alone.

## Relativistic test on a static tidally perturbed TOV star and Schwarzschild exterior

To test the full relativistic convention—proper-distance screens, areal-radius labelling $r_i(\ell_i)$, the 4D electric Weyl curvature tensor $C(e_{\hat A}, u, e_{\hat B}, u)$, and the Schwarzschild $A(r)/B(r)$ basis columns—`check.py` integrates the static TOV equations and Hinderer's exact $\ell = 2$ interior perturbation ODE ([arXiv:0711.2420](https://arxiv.org/abs/0711.2420), Eq. (15)) for relativistic $n = 1$ polytropes ($p = K\rho_0^2$, $\varepsilon = \rho_0 + p$, $K = 100$ in $G = c = 1$ units) tuned to compactnesses $C = M/R = 0.15$ and $0.18$, evolving rest-mass density $\rho_0$ directly so the ODE is smooth through $p(R) = 0$ (RK4 step-halving relative error $\le 2.5 \times 10^{-8}$). The exterior vacuum continuation uses $H(r) = A(r) E + B(r) Q$ with $Q = -\lambda_{\mathrm{Hinderer}} E$, $\lambda_{\mathrm{Hinderer}} = \frac{2}{3} k_2 R^5$ (Eq. (23) of Hinderer 2008), and the exact algebraic vacuum function
$$
 K(r)=\frac{(r^2 - Mr - M^2)H(r) + \frac{1}{2}Mr(r-2M)H'(r)}{r(r-2M)},
$$
which satisfies $K'(r) = H'(r) + \frac{2M}{r(r-2M)}H(r)$ identically. The closed-form expression
$$
 B(r)=\frac{15}{16M^3}\left[3(X^2-1)\ln\frac{X-1}{X+1}+\frac{6X^3-10X}{X^2-1}\right]
$$
matches the reduction-of-order quadrature to $< 10^{-7}$ relative error.

Four proper-distance screens $\ell_i$ are placed at isolated areal radii $r_i/R \in \{1.5, 2.0, 2.6, 3.3\}$ via $\ell(r) = \ell(R) + \int_R^r (1-2M/r')^{-1/2}\,dr'$. At each screen and Gauss–Legendre polar angle $\theta_q$ ($n = 24, 48$), the full 4D perturbed static metric $g_{\mu\nu}(r,\theta;\epsilon)$ is evaluated at the *perturbed* proper-distance geodesic endpoint $r_{\mathrm{pert}}(\ell_i,\theta_q) = r_i + \epsilon\,\delta r(\ell_i) P_2(\cos\theta_q)$ ($\delta r(\ell_i) = \frac{1}{2}\sqrt{1-2M/r_i}\int_0^{r_i} H(1-2m/r)^{-1/2}\,dr$, $\epsilon = 10^{-6}$), and the orthonormal electric curvature difference $E_{\hat\theta\hat\theta}-E_{\hat\phi\hat\phi}$ and 4D vacuum Ricci tensor $R_{\mu\nu}$ are computed directly from the metric via 4th-order central finite differences (confirming $\max r^2|R_{\mu\nu}| \le 7.1\times 10^{-8}$, so $C_{\alpha\beta\gamma\delta} = R_{\alpha\beta\gamma\delta}$). Fitting the projected screen coefficients $2r_i^2 b_{i0}$ to the Schwarzschild $A/B$ columns across four shell pairs yields:

| Model ($C, M, R, k_2, \lambda_{\mathrm{Hinderer}}$) | Shell pair $(r_1, r_2;\, r_3)$ | Proper radii $(\ell_1, \ell_2)$ | $\lambda_{\mathrm{scr}}$ (rel. err.) | 3rd-shell res. | Finite-$\epsilon$ err. (res.) | Naive Newt. bias (res.) |
|---|---|---|---:|---:|---:|---:|
| $C=0.15$ ($M=1.459, R=9.724, k_2=0.07393, \lambda=4285.37$) | $(1.5R, 2.0R;\, 2.6R)$ | $(1.69R, 2.24R)$ | $4285.44$ ($1.6\times 10^{-5}$) | $2.5\times 10^{-7}$ | $1.1\times 10^{-5}$ ($4.0\times 10^{-7}$) | $324\%$ ($2.7\times 10^{-2}$) |
| | $(1.5R, 2.6R;\, 3.3R)$ | $(1.69R, 2.88R)$ | $4285.41$ ($8.1\times 10^{-6}$) | $2.4\times 10^{-7}$ | $2.0\times 10^{-6}$ ($1.4\times 10^{-6}$) | $464\%$ ($2.3\times 10^{-2}$) |
| | $(2.0R, 2.6R;\, 3.3R)$ | $(2.24R, 2.88R)$ | $4285.24$ ($3.2\times 10^{-5}$) | $1.9\times 10^{-7}$ | $6.6\times 10^{-5}$ ($1.3\times 10^{-6}$) | $1098\%$ ($1.7\times 10^{-2}$) |
| | $(1.5R, 3.3R;\, 2.0R)$ | $(1.69R, 3.62R)$ | $4285.38$ ($7.1\times 10^{-7}$) | $4.0\times 10^{-7}$ | $4.4\times 10^{-5}$ ($1.4\times 10^{-6}$) | $574\%$ ($4.1\times 10^{-2}$) |
| $C=0.18$ ($M=1.627, R=9.041, k_2=0.05296, \lambda=2132.77$) | $(1.5R, 2.0R;\, 2.6R)$ | $(1.74R, 2.30R)$ | $2132.77$ ($2.3\times 10^{-7}$) | $7.1\times 10^{-8}$ | $3.9\times 10^{-5}$ ($7.0\times 10^{-7}$) | $588\%$ ($3.3\times 10^{-2}$) |
| | $(1.5R, 2.6R;\, 3.3R)$ | $(1.74R, 2.96R)$ | $2132.76$ ($2.6\times 10^{-6}$) | $5.3\times 10^{-8}$ | $6.6\times 10^{-5}$ ($8.7\times 10^{-7}$) | $821\%$ ($2.8\times 10^{-2}$) |
| | $(2.0R, 2.6R;\, 3.3R)$ | $(2.30R, 2.96R)$ | $2132.73$ ($1.7\times 10^{-5}$) | $4.0\times 10^{-8}$ | $2.1\times 10^{-4}$ ($7.4\times 10^{-7}$) | $1902\%$ ($2.1\times 10^{-2}$) |
| | $(1.5R, 3.3R;\, 2.0R)$ | $(1.74R, 3.71R)$ | $2132.76$ ($4.6\times 10^{-6}$) | $1.0\times 10^{-7}$ | $9.9\times 10^{-5}$ ($1.3\times 10^{-6}$) | $1003\%$ ($5.1\times 10^{-2}$) |
| Schwarzschild BH ($M=1, k_2=0$) | $(3M, 4M;\, 5.2M)$ | — | $-5.5\times 10^{-7}$ | $1.7\times 10^{-9}$ | — | — |

The relativistic $A/B$ proper-distance screen fit matches Hinderer's $\lambda$ to $2.3\times 10^{-7}$–$3.2\times 10^{-5}$ (limited only by the 4th-order finite-difference floor of the numerical 4D curvature evaluator) with third-shell residuals $\le 4.0\times 10^{-7}$, confirms zero bias from the $O(\epsilon)$ perturbed proper-distance endpoint shift, and recovers $\lambda_{\mathrm{scr}} = 0$ for the perturbed Schwarzschild black hole—whereas naive Newtonian columns $(r^2, -3/r^3)$ suffer $324\%$–$1902\%$ bias and $O(10^{-2})$ third-shell residuals on the same relativistic data. This remains a static linear-tide relativistic validation; nonstatic and nonlinear binary-merger contributions remain open.

## Finite-strength ambiguity

In a single aligned component let $a,b$ be the two radial columns and add a contaminating term $c_i$ to shell $i$. With $\Delta=a_1 b_2-a_2 b_1$,
$$ \delta E=(b_2 c_1-b_1 c_2)/\Delta,\quad
\delta Q=(a_1 c_2-a_2 c_1)/\Delta,\quad
\widehat\lambda-\lambda=-(\delta Q+\lambda\delta E)/(E+\delta E).$$
For $|\delta E|<|E|$ this bounds the bias in terms of an independently bounded contaminant. The third-shell residual is $c_3-a_3\delta E-b_3\delta Q$. It vanishes identically for $c_i=\kappa b_i$, even though the bias is $-\kappa/E$. A third shell tests inconsistency but cannot certify purity. The code also gives the bias and residual of the reviewer's $r^4$ example. A time-dependent tide, magnetic couplings and nonlinear vacuum fields require separate modeling.
