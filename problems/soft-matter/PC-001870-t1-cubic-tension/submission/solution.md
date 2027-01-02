# A singular transverse component makes a cubic mode predict a T1 exchange

PC-1870 · [Higher-order anharmonic spectral signatures and universality of plastic defects in confluent biological tissues](https://openrsi.foundation/openrsi-physics/commons/p/PC-001870/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The minimum of 2κ³/(3τ²) is asymptotic to the relaxed collapse cost Kx²/2 even when the softest stiffness stays positive. The optimal transverse displacement divided by the longitudinal one is asymptotic in magnitude to √(2Kx/C). Two area–perimeter ensembles give the same square-root lower tail for regular threshold sampling and pinpoint the next T1 patch. Changing the threshold law changes the exponent.

The theorem needs an isolated edge, positive limiting line tension and a regular longitudinal Hessian. The explicit tests pin the exterior vertices. Collective unpinned disorder and Voronoi constraints are outside these tests.

The minimum cubic statistic at an isolated positive-tension collapse, its normalization relative to the true barrier, and an exact quasistatic localization and scaling test in two pinned vertex ensembles.

## A local statement including relaxation

Use coordinates $(X,Y,Z)$ with the edge vector $2(X,Y)$, rotating the frame for each base configuration so that $(X,Y)=(x,0)$, $x\downarrow0$. $Z$ includes the midpoint and all other free variables after removing rigid motions. For a single shrinking edge with all other lengths bounded away from zero, the area–perimeter energy on the current topology has the form
$$
 U=F(X,Y,Z)+C(X,Y,Z)\sqrt{X^2+Y^2}.
$$
Areas are smooth and squared edge-length terms are absorbed into $F$. Assume smooth convergence through three derivatives of the regular data near a branch of stationary points, $C\to C_0>0$, and positive definite limiting Hessian $H$ in $(X,Z)$ of $F+CX$. Set $K=\min_z H[(1,z),(1,z)]>0$. Define the mode by the global minimum of the question's cubic quotient. Homogeneity makes the choice of coordinate normalization immaterial.

The local relaxed cost to reach zero length is $Kx^2/2+o(x^2)$. In fact one can stay at $Y=0$ and minimize over $Z$ as $X$ goes from $x$ to zero. Uniform positive curvature and stationarity give the expansion by the Schur complement and the maximum on this path is the endpoint. Every local collapse must pay at least that endpoint cost.

For a direction $(h,y,z)$ of unit Hessian cost $\kappa=1$, we have bounded $h,z$ and $y=O(\sqrt x)$ by completing squares in the Hessian, since its only divergent entry is $C/x$ in the transverse slot. Write $y=\sqrt{x}\,w$. Uniformly on this set,
$$
 1=H[(h,z),(h,z)]+C_0w^2+o(1),\qquad
 x\tau=-3C_0 h w^2+o(1).
$$
The second identity uses the third derivative of the length, $-3hy^2/x^2$; derivatives hitting $C$ contribute only bounded terms to $\tau$. Thus maximizing $|x\tau|$ amounts in the limit to maximizing $3|h|(1-Kh^2)$. The optimizer satisfies $Kh^2=1/3$, $C_0w^2=2/3$, with $z$ the relaxing direction at that $h$. These bounds are attained asymptotically by substituting that vector and renormalizing. Consequently
$$
 B_{\min}\sim Kx^2/2,\qquad |y/h|\sim\sqrt{2Kx/C_0}.
$$
Using the purely longitudinal trial direction can miss the signal entirely. With the sign chosen for negative cubic term the direction points towards extension. Its **support** locates the collapsing edge, and its cubic extrapolated displacement should not be used as a collapse path. Quadratic bond-length scaling of the physical barrier itself has precedents in the geometry literature below. The result here concerns the unrestricted cubic derivative quotient.

## A controlled test in confluent tilings

Tile by rectangular patches with pinned corners $(\pm a,\pm b)$ relative to each center. Join the two interior vertices $(\pm x,0)$ together and each to the two corners on its side. Patch boundaries are cell edges. Use half the sum of squared area deviations plus $k/2$ times the sum of squared perimeter deviations. The top and bottom target areas are $1+d$, the others $1-d$. All target perimeters are $P=2+2\sqrt2-t$ with $t=1/4$. Use $k=1/2$ and $k=2$ as separate ensembles. Impose quasistatic pure shear $a=e^\gamma,b=e^{-\gamma}$. By reflection the center and angle are stationary on the horizontal branch and the restricted energy is
$$
 2(bx-d)^2+k[(2a+2x+2l-P)^2+(2b+2l-P)^2],\qquad l=\sqrt{(a-x)^2+b^2}.
$$
At zero strain the collapse threshold is $d_0=kt(1-\sqrt2)$. For small positive $g=d-d_0$ the stable length and the next collapse strain satisfy
$$
 x\sim4g/K,\quad \gamma_c\sim4g/J,\quad
 K=4+2k[(2-\sqrt2)^2+2+\sqrt2t],\quad
 J=8k+4kt(1-2\sqrt2)>0 .
$$
Indeed at the threshold $U_x=-4g$ at zero length and its $x,\gamma$ derivatives are $K,J$. Reflection decouples the regular midpoint block, which is positive by the positive tension on nonparallel corner spokes and the squared first variations (areas are affine in a common translation). The singular transverse stiffness is $4kt/x+O(1)$. The new vertical edge has opening derivative $4d_0+4kt(1-\sqrt2)<0$ in the limiting patch, by exchanging axes and reversing $d$. Hence the zero is an actual exchange opportunity with downhill opening.

In a finite array with $g_i=\epsilon c_i$ for distinct fixed positive $c_i$, the global cubic minimum lives on the patch of smallest $c_i$ for all small enough $\epsilon$. Indeed the Hessian costs add and $|\sum \tau_i|\le\max_i(|\tau_i|/\kappa_i^{3/2})\sum\kappa_i^{3/2}$, strictly worse than concentrating cost when multiple costs are positive. This identifies the first patch to flip, with a mode on its two endpoints. Within each ensemble sample the gaps independently near zero with $\Pr(g<u)\sim D u^\beta$, $\beta>0$. Since $B\sim8g^2/K$, the per-patch low tail is $D(KB/8)^{\beta/2}$ asymptotically. Both models give exponent $1/2$ for smooth positive gap density, but no arbitrary-ensemble universality follows.

## Verification

The accompanying SciPy calculation solves the stationary length and checks the analytic trial tilt using unexpanded spoke and central length derivatives, down to gap 10⁻⁸. The minimization and the next-event comparison are analytic.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 onset.py`.

## Sources

[Official statement for PC-1870](https://openrsi.foundation/openrsi-physics/commons/p/PC-001870/)

- [Cubic modes in disordered solids](https://arxiv.org/abs/1507.06931)
- [Epithelial geometry and quadratic barriers](https://iopscience.iop.org/article/10.1088/1367-2630/abcbc7)
- [Geometry of T1 transitions](https://journals.aps.org/pre/abstract/10.1103/kdnb-bxdx)
