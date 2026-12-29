# PC-5103 · Discretization errors for a manufactured ten-component Kerr mode on 24 layouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5103) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12264#issuecomment-8178082805) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/52b79b45062c4e7276b1fdfad358f8ae098c5248/problems/PC-005103-kerr-lorenz-mmode-preconditioning)

## A test that separates algebraic and discretization error

The earlier residual survey could not establish outgoing accuracy. In particular the review reports order-to-order differences of about 90% or more in several strong-field runs and large discrepancies even at the suggested high orders for some $m=20$ cases. I withdraw that order estimate, the physical accuracy claims and the old spectral guarantees. Here I give an exact-reference benchmark for the same coupled DG discretization with a different, controlled right-hand side.

## Fixed layout and the role of the light surfaces

Use $M=1$, $\Omega=(r_0^{3/2}+a)^{-1}$ and $\omega=m\Omega$. In the equatorial plane the norm of $K=\partial_t+\Omega\partial_\phi$ times $r$ is
$$
\Omega^2 r^3-(1-a^2\Omega^2)r+2(1-a\Omega)^2.
$$
This follows by inserting $g_{tt}=-1+2/r$, $g_{t\phi}=-2a/r$, $g_{\phi\phi}=r^2+a^2+2a^2/r$. Use the two positive roots $L_1<r_0<L_2$. Between them $K$ is timelike on the equator. In Boyer–Lindquist coordinates the quadratic azimuthal-frequency factor for $e^{im(\phi-\Omega t)}$ is $m^2 K^2/(g_{tt}g_{\phi\phi}-g_{t\phi}^2)$ by inversion of that two by two block. The denominator is negative outside the horizon on the equator. Thus extending the middle slice beyond a light surface permits an opposite-sign term of order $m^2$, competing with the positive radial and angular derivative energies. This is a motivation for the layout. It gives no positivity theorem for the full coupled DG matrix.

Put
$$
r_v=L_1+0.30(r_0-L_1),\quad r_u=r_0+0.90(L_2-r_0),\quad
b=0.45\min(r_0-r_v,r_u-r_0).
$$
The compact coordinate is $\sigma=r$ up to $r_u$, then $\sigma=2r_u-r_u^2/r$. Use radial edges $r_+,r_v,r_0-b,r_0+b,r_u,2r_u$ and $z=\cos\theta$ edges $-1,-1/2,1/2,1$. The horizon and outgoing regions each occupy one radial element. The heuristic far-zone phase $\Phi=(m+1)/(2\Omega r_u)$ retains its dependence on both orbit and spin. For $(0.99,1.6,20)$ it is $16.118$, well above $10.5$. It sets no error bound.

## Manufactured field and independent derivatives

The test uses the ten regularized ingoing-coordinate tensor components in the order $vv,vr,vz,v\varphi,rr,rz,r\varphi,zz,z\varphi,\varphi\varphi$ of the code. Take
$$
U=f(\sigma)(1-z^2)^2(1+0.3z)
(1,-0.5,0.3i,0.4,0.7,-0.2i,0.6,0.25,-0.25i,-0.25)^T .
$$
On the middle region $f_t=\cos q+0.3\sin q$ with $q=(\sigma-r_v)/(r_u-r_v)$. At interface $s=v,u$ use $F_s=f_t(r_s)$ and
$$
D_s=f_t'(r_s)\pm i\omega (r_s^2+a^2) F_s/\Delta(r_s),
\qquad \Delta=r^2-2r+a^2,
$$
with plus at $v$, minus at $u$. For $d_s=\sigma-r_s$ take
$$
f_v=F_v+D_v d_v+0.1d_v^2,\qquad f_u=F_u+D_u d_u+\cos(2d_u/r_u)-1.
$$
The field is continuous and the outward derivative jump, right minus left, multiplied by $\Delta/(r_s^2+a^2)$ is $-i\omega F_s$ for $f$ at both interfaces. This is the change of slicing between ingoing, central and outgoing times for the mode convention above.

The source is the continuous operator evaluated with analytic first and second derivatives, multiplied by the quadrature masses. Write $s'=d\sigma/dr$. Its principal terms are
$$
-\partial_\sigma\!\left(\frac{\Delta s'}{r^2+a^2}U_\sigma\right)
-\partial_z\!\left(\frac{1-z^2}{(r^2+a^2)s'}U_z\right).
$$
The lower terms are $G_r U_\sigma+(G_z U_z+B U)/s'$, with the full ten-component coefficients computed by the same Kerr routine used in the matrix. Thus the test checks discretization, interface handling and solution of that implemented operator. A shared error in the continuum coefficient routine could survive. No divergence-free stress tensor or point-particle puncture is assumed.

Use Legendre–Gauss nodes, strong-form internal penalty DG with penalty coefficient 1.5, a two-level V-cycle with two Schwarz passes per smoothing application and one layer of overlap, and an unshifted radial block-tridiagonal coarse solve at $(3,3)$. The counts below are right-preconditioned GMRES steps from zero with restart 50, cap 60 and explicit relative residual test $10^{-10}$. For any set $D$ of nodes the reported error is
$$
E_D=\left(\sum_{p\in D}\|U_h(p)-U(p)\|^2/\sum_{p\in D}\|U(p)\|^2\right)^{1/2}.
$$
Use all nodes for $E$ and the three outer elements for $E_u$. These are unweighted nodal errors of the regularized field.

## Accuracy rule and measured costs

For this field on these 24 configurations take **eight radial and eight angular nodes per element**, i.e. degree seven in each direction. The measured targets are $E<0.0012$ and $E_u<0.001$. The analytic reference permits a direct tolerance test. The angular polynomial is already representable from six nodes, although the flux and coefficients may still incur angular discretization errors. The trigonometric part of the outgoing profile spans only two radians. Applying this order rule to an unknown outgoing profile would require fresh refinement and accuracy checks.

| $a$ | $r_0$ | $m$ | $\Phi$ | Steps | Residual | $E$ | $E_u$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.99 | 1.6 | 20 | 16.118 | 9 | 8.55e-11 | 8.22e-08 | 5.77e-08 |
| 0.99 | 1.6 | 12 | 9.978 | 13 | 1.8e-11 | 4.92e-07 | 2.09e-07 |
| 0.95 | 2.1 | 15 | 11.093 | 12 | 2.4e-11 | 1.54e-07 | 6.98e-08 |
| 0.9 | 2.4 | 20 | 14.023 | 10 | 3.42e-11 | 4.77e-08 | 2.28e-08 |
| 0.9 | 2.4 | 12 | 8.681 | 16 | 2.18e-11 | 3.61e-07 | 2.29e-07 |
| 0.9 | 3.0 | 15 | 10.029 | 14 | 3.02e-11 | 7.88e-08 | 7.16e-08 |
| 0.9 | 3.0 | 8 | 5.641 | 19 | 5.64e-11 | 1.16e-06 | 1.34e-06 |
| 0.9 | 3.0 | 1 | 1.254 | 22 | 3.98e-11 | 0.00017 | 0.000107 |
| 0.9 | 6.0 | 12 | 7.384 | 13 | 3.11e-11 | 3.53e-07 | 2.12e-07 |
| 0.5 | 4.23 | 15 | 9.535 | 14 | 4.88e-11 | 1.73e-07 | 1.69e-07 |
| 0.5 | 4.23 | 5 | 3.576 | 16 | 4.5e-11 | 7.41e-07 | 8.3e-07 |
| 0.5 | 6.0 | 8 | 5.129 | 15 | 4.47e-11 | 4.45e-07 | 4.97e-07 |
| 0.0 | 4.0 | 20 | 13.063 | 13 | 3.45e-11 | 6.73e-08 | 6.39e-08 |
| 0.0 | 4.0 | 15 | 9.953 | 15 | 8.06e-11 | 2.25e-07 | 2.29e-07 |
| 0.0 | 4.0 | 12 | 8.086 | 16 | 4.5e-11 | 3.77e-07 | 3.96e-07 |
| 0.0 | 4.0 | 5 | 3.732 | 16 | 4.95e-11 | 1.01e-06 | 1.01e-06 |
| 0.0 | 6.0 | 20 | 12.043 | 11 | 4.35e-11 | 1.07e-07 | 9.66e-08 |
| 0.0 | 6.0 | 12 | 7.455 | 13 | 7.03e-11 | 2.43e-07 | 2.37e-07 |
| 0.0 | 6.0 | 2 | 1.72 | 16 | 4.72e-11 | 7.52e-05 | 5.58e-05 |
| 0.0 | 10.0 | 15 | 8.872 | 10 | 8.81e-11 | 2.53e-07 | 1.62e-07 |
| 0.0 | 10.0 | 2 | 1.664 | 15 | 3.98e-11 | 0.00109 | 0.000892 |
| -0.6 | 8.0 | 15 | 8.996 | 11 | 3.33e-11 | 1.98e-07 | 1.75e-07 |
| -0.6 | 8.0 | 12 | 7.309 | 12 | 5.85e-11 | 2.62e-07 | 2.31e-07 |
| -0.6 | 8.0 | 2 | 1.687 | 16 | 3.35e-11 | 0.000212 | 0.000165 |

The [full data](verification_output.txt) include $(7,7)$ everywhere and $(5,5),(7,8),(8,7)$ at five points. For $(0.9,3,1)$ the five-node residual is $4.13\times10^{-11}$ even as $E_u=0.48$. At $(7,7),(7,8),(8,7),(8,8)$ the outgoing errors are $0.00171,0.00171,0.000107,0.000107$. For $(0.99,1.6,20)$ the same four errors are $1.58\times10^{-7},1.58\times10^{-7},5.77\times10^{-8},5.77\times10^{-8}$. In both cases radial refinement accounts for nearly all the improvement over this step. The different scale and ordering of these errors relative to the original source underlines source dependence.

## Negative evidence on shifts

The prior Suite 4 data contradict the proposed wide-domain fallback. The frequency-shifted variant missed tolerance at 60 iterations on C2-wide and needed 50 on A3-wide, versus 30 and 45 for the unshifted baseline. Both shifted variants left five left-half-plane Ritz values on A3-wide. I withdraw the fallback and spectrum claims. The review also finds little change in high-$m$ counts upon removing the block-Thomas solve, with some benefit at low $m$. The earlier high-$m$ improvement is attributable to the domain layout on that evidence. The present experiment keeps the coarse solve fixed and makes no independent speedup claim for it.


## Scope of the conclusion

A controlled test of the proposed light-surface layout and the discretization of the coupled Kerr mode equations. The source is manufactured. Accuracy and suitable orders for a physical circular-orbit source, resolution of its outgoing oscillations and a robust wide-domain preconditioner remain open.

[Sources and reproduction](README.md)
