# PC-2014 · A numerical neutral gCFL point and a quantitative small-field exclusion test

**Partial result.** Partial, model-specific obstruction. The implication from three explicit input inequalities is analytic. The inputs are numerical, without interval certification. This very small exclusion ball says nothing about stabilization at physically large fields or other branches.

The previous continuity test lacked a solved point and numerical radius. This revision solves the gap and neutrality equations, includes the quadratic subtraction, tests color susceptibility, cross-checks the spatial Hessian by direct free-energy differences and bounds motion of the neutral point.

## One prescribed potential

Use MeV throughout. Fix $\mu=500$, $T=0.5$, $m=M_s^2/\mu=100$, sharp three-momentum cutoff $\Lambda=800$ and the effective strange chemical shift $-m/2$. Follow Fukushima's three real antisymmetric gaps. In color-major order, let
$$D=\sum_{a=1}^3\Delta_a E_a\otimes E_a,\qquad (E_a)_{bc}=\epsilon_{abc},$$
$$\nu=\mu I+I_c\otimes\mathrm{diag}(-2\mu_e/3,\mu_e/3,\mu_e/3-m/2)+C\otimes I_f.$$
Here $C=\mu_3T_3+\mu_8\,\mathrm{diag}(1,1,-2)/3+\sum_{a=1,2,4,5,6,7}\mu_aT_a$ with $T_a=\lambda_a/2$ (Gell-Mann). Write $\xi$ for the three gaps and nine chemical coordinates. Use $B_i=\sum_a B_i^aT_a$, $B_i^a=g A_i^a$, with identity in flavor space understood. Fix $g=1$ for the classical magnetic term. Take a homogeneous NJL model in which the chemical potentials are charge multipliers. We include the magnetic commutator energy, without dynamical temporal gauge fields or a photon.

In a time-reversed hole spin basis put $H_0=\left(\begin{smallmatrix}-\nu&D\\D&\nu^T\end{smallmatrix}\right)$ and $J_i=\mathrm{diag}(B_i,B_i^T)$. For chirality $\chi=\pm1$ use
$$H_\chi=I_2\otimes H_0+\chi\sum_i\sigma_i\otimes(p_i\tau_3-J_i),$$
where $\tau_3$ is the particle-hole sign. This defines the finite-source convention. The sign change of the spin Pauli matrices under time reversal gives equal signs for the two spatial couplings and opposite signs for the two chemical couplings. Up to constants independent of the variables take

$$
\begin{aligned}
W={}&\tfrac12 K\sum_a\Delta_a^2-\frac{\mu_e^4}{12\pi^2}-\frac{\mu_e^2 T^2}{6}
-\frac{T}{2}\sum_\chi\int_{|p|\le\Lambda}\frac{d^3p}{(2\pi)^3}
\operatorname{Tr}\log(2\cosh(H_\chi/(2T)))\\
&+\frac{\Lambda^2}{4\pi^2}\sum_{ia}(B_i^a)^2+
\sum_{i<j}\|[B_i,B_j]\|_F^2 .
\end{aligned}
$$

The Hessian of the quadratic term is $3\Lambda^2/(6\pi^2)$ per source, precisely Eq. (73) divided by $g^2$. At zero field the two chiralities give equal traces, recovering the counting in Eq. (8). The fixed $K=2/G=350347.3177344452$ is calibrated by imposing equal gap 25 at $T=m=0$. No coefficient is tuned to favor a spatial background.

## Numerical input at zero field

Use the fixed reference coordinates
$$\xi_*=(3.56080286473,19.22831990717,26.45412916730,26.49267342094,-8.12110556357,-5.26352079081,0,\ldots,0)$$
in order $(\Delta_1,\Delta_2,\Delta_3,\mu_e,\mu_3,\mu_8,\text{off-diagonal colors})$. At $B=0$ the two helicities reduce to $H_0\pm p\tau_3$. Differentiate the trace using $-\tfrac12\tanh(E/2T)$ and solve all six diagonal gap and charge equations. Simultaneous diagonal color phase rotations with inverse flavor phases preserve the gap matrix and diagonal potentials. Off-diagonal charges therefore vanish, and their Hessian splits into three independent real-imaginary pairs, each scalar on that pair. This also forbids their mixing with the six neutral coordinates. The mismatched $bd,gs$ pair has half-splitting about 25.6, exceeding $\Delta_1$, with crossings inside the cutoff.

For the curvature along one Cartesian color-1 field, let $E_{si},U_s$ denote eigenvalues and eigenvectors of the helicity blocks and $J=\mathrm{diag}(T_1,T_1^T)$ with flavor restored. The loop piece is
$$
-\tfrac12\int_0^\Lambda \frac{p^2 dp}{2\pi^2}\sum_{s,t,i,j}
 w_{st}|(U_s^\dagger J U_t)_{ij}|^2
 \frac{\tanh(E_{si}/2T)-\tanh(E_{tj}/2T)}{E_{si}-E_{tj}} .
$$
Use the derivative at coincidence. The squared longitudinal and transverse spin elements average to $w_{ss}=1/3$, $w_{s,-s}=2/3$. The color susceptibilities use the corresponding chemical vertex, diagonal in helicity. The other scalar entries come from centered differences of the analytic gradient. $W_{B\xi}=0$ at zero field by rotations.

The included run uses composite eight-point Gauss integration with 72, 144 and 288 panels on $[360,580]$, eight panels on each outer interval. The normalized spatial curvature $W_{11}/(\mu^2/(6\pi^2))$ is $-0.09720806,-0.09720811,-0.09720811$. The direct finite-source second differences of the spin-resolved potential at steps 0.1 and 0.05 give $-0.09720768$ and $-0.09720902$. At zero stress with gaps 25 the check gives $0.89231$, to compare with the published 0.892. The six-coordinate Hessian has closest eigenvalue to zero near $-598.08$ for steps $10^{-3}$ and $10^{-4}$. The smallest off-diagonal magnitude exceeds 18000. The separate fixed-center test includes a 480-panel run. These checks motivate the following numerical hypotheses at $(0,\xi_*)$:
$$
\|W_\xi\|\le10^{-5},\qquad
\sigma_{\min}(W_{\xi\xi})\ge500,\qquad W_{11}\le-350.
$$
The first bound is in MeV cubed and the others in MeV squared. Floating point refinement is evidence, not an enclosure of integration or rounding errors.

## A radius including neutral readjustment

All norms on real coordinates are Euclidean. A unit change of the joint variables has vertex norm below 3. Indeed the gap block has maximum absolute row sum at most $\sqrt2\|\delta\Delta\|$, the chemical part is bounded by $(2/3)|\delta\mu_e|+\sqrt{2/3}\|\delta\mu_c\|$ by the Frobenius norm, and the three spatial matrices contribute at most $\sqrt{3/2}\|\delta B\|$. Combine by Cauchy–Schwarz. For Hermitian $H$ the Matsubara resolvent has norm at most $1/|\omega_n|$. Three derivatives of the log determinant give two cyclic orders. Including the Nambu factor and both chiralities the loop third derivative has norm bounded by
$$
72\cdot 3^3\frac{\Lambda^3}{6\pi^2}\frac{7\zeta(3)}{4\pi^3T^2}.
$$
Here $T\sum_n|\omega_n|^{-3}=7\zeta(3)/(4\pi^3T^2)$. **The bound uses 72 for the two chiralities**, even though the reduced numerical eigensystems have size 18. With $\zeta(3)<1.203$ this is below $4.57\cdot10^9$. The electron derivative is below 10 near this center. Expanding each squared commutator and using $\|[X,Y]\|_F\le2\|X\|_F\|Y\|_F$ bounds the magnetic third derivative by $288\|B\|$ for $g=1$. Hence $C=5\cdot10^9$ bounds the Hessian Lipschitz constant on the joint ball of radius $10^{-6}$.

Set $\rho=10^{-8}$, $r=3\cdot10^{-8}$, $q=159$ so $C\sqrt{\rho^2+r^2}<q$. For any $|B|\le\rho$, write $S=W_{\xi\xi}(0,\xi_*)$. The map
$$u\longmapsto u-S^{-1}W_\xi(B,\xi_*+u)$$
has Lipschitz constant at most $q/500$ on $|u|\le r$. Taylor expansion with vanishing mixed block bounds the image norm by $(10^{-5}+C(\rho^2+r^2)/2)/500=2.5\cdot10^{-8}<r$. Thus a unique local readjustment exists, without minimizing in the chemical potentials. Along it the neutral curvature is the Schur complement. In the same unit spatial direction its Rayleigh quotient is bounded above by
$$-350+q+q^2/(500-q)<-116.$$
Consequently any stationary point in this local branch has a negative direction. This includes the entire noncommuting family $B_x=tT_1,\ B_y=tT_2,\ B_z=0$ for $0<|t|\le7\cdot10^{-9}$ MeV. It excludes no large-field solution. This is a conditional quantitative implication of the numerical hypotheses, not a certified solution of dense QCD.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002014/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13761#issuecomment-8233764226) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/80571a7c380d3924a29d6ae0509dd5d4c611e468/problems/nuclear/PC-002014-noncommuting-cfl) · [Sources and checks](README.md)
