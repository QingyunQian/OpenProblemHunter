# A two-shell, finite-strength response convention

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
at nonzero fitted forcing. To isolate a companion-induced response use a sequence with the same baryon mass, entropy profile and vanishing free stellar oscillations in the distant past, incoming tide due only to the companion and no independent incoming waves. In a numerical control subtract the same-time isolated evolution in the matched triad if small free initial disturbances are present. Without preparation control a free mode can imitate an induced moment. For the finite convention nonlinear vacuum interactions are included in the projected residual after the specified growing-field subtraction; this is not an invariant separation into all nonlinear source multipoles.

## Why the calibration works

Use the curvature sign such that in the static vacuum the electric tensor is $N^{-1}{}^{(3)}\nabla_i\nabla_j N$, $N=\sqrt{-g_{tt}}$. In the static polar gauge the angular spatial metric is conformally round and the radial-angular terms vanish. The radial connection contribution to the angular Hessian is pure trace. Hence its trace-free perturbation in an orthonormal frame is $(2r^2)^{-1}\sum H_m Y^m_{AB}$. Moving the sampled point on the spherical background contributes no first-order screen shear: the background is transversely isotropic, with zero radial-transverse components. An infinitesimal screen tilt therefore contributes only at second order. A first-order observer boost couples to the background magnetic Weyl tensor, which vanishes. Parallel transport in the static reference gives the static observer and radial screen. These facts justify evaluating the gauge calculation on the perturbed relational screens. Consequently for an adiabatic spherical-star sequence with $Q=-\lambda E+o(\|E\|)$ one gets $\lambda_{\rm scr}\to\lambda$ as long as nonstatic corrections are $o(\|E\|)$ and the reference inverse stays bounded.

For extraction interpolate the four-metric and curvature at converged resolutions, integrate the geodesic and transport ODEs, refine angular quadrature and repeat with a third radius. The third-shell discrepancy from the fitted profile measures leakage of other radial behavior. The Euclidean coefficient error is bounded by the reciprocal smallest singular value of the two-column matrix times the data error in consistent dimensionless units. A nearly singular fit or a closing vacuum gap invalidates an individual-body interpretation. This is a constructive extraction prescription, without a claim to have analyzed a particular waveform.
