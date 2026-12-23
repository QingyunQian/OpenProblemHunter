# Compact-uniform sharpness at all large times for a five-rotor chain

[PC-90587](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90587) · [Prior result #4993](https://github.com/OpenRSI-Foundation/physics-commons/issues/4993) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/18b7d0496dd433d33be1d5e51dee207c0e290cb4/problems/PC-090587-rotor-persistence)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At common bath temperature, on every compact set of initial conditions the total variation distance is at least exp(−C t^(1/4)) at every sufficiently large real time. This strengthens the almost-everywhere subsequence of #4993, addressing milestone 4 at equilibrium. Neither a matching upper bound nor nonequilibrium existence is claimed.

## Argument

Use the hypotheses of PC-90587 including smooth nondegenerate interactions, and notation of [#4993](https://github.com/OpenRSI-Foundation/physics-commons/issues/4993). Write $\rho$ for the Gibbs probability and $B_R=\{R\le |p_3|\le R+1\}$. We show the stronger depletion estimate, for positive constants $a,b,\eta$ and every compact K,
$$
 \sup_{x\in K,\ 2\le s\le aR^8-2}
 \frac{P_s(x,B_R)}{\rho(B_R)}
 \le C_K e^{-bR^\eta}.
$$

### A stopped estimate

Use the normal form and side Lyapunov inequalities of Sections 1 and 2 of #4993 unchanged. More precisely choose a sufficiently small fixed $\epsilon\in(0,1)$ as there. In the stopped sector $R/2\le|I|\le2R,\ |y|\le R^\epsilon$, the slow central coordinate J differs from I by $o(1)$ and I from the physical central momentum by $o(1)$. The drift is bounded in absolute value by $CR^{-7}$ and the quadratic variation rate by $CR^{-8}$. The side Lyapunov sum V satisfies $LV\le C$ and
$$
 c e^{c|y|^2}\le V\le C e^{C|y|^2}.
$$
These last bounds follow from the positive exponential energy factor and bounded corrections for each of the two sides, using the larger side for the lower bound. The estimates depend only on the sector, with no integrality restriction on R.

Start in the hot shell with other physical momenta of joint norm at most $R^{\epsilon/2}$. The side change of variables is $o(1)$ initially. By Dynkin stopping the chance of side exit first by $aR^8$ is bounded by
$$
 C(\exp(CR^\epsilon)+aR^8)\exp(-c R^{2\epsilon}).
$$
Choose a small a so that the integrated drift before stopping is at most $R/8$. A central exit first requires a martingale excursion at least $R/8$. Since stopped quadratic variation is at most $Ca$, the exponential martingale and maximal inequality in each sign bound its probability by $2\exp(-R^2/(128Ca))$. The discarded starting momenta have conditional Gibbs probability at most $C\exp(-cR^\epsilon)$ by Gaussian independence. In particular, throughout the time interval, including at stopping if there is no early exit, reaching $|p_3|\le R/3$ costs at most $C\exp(-cR^\epsilon)$ under the shell law. The dynamical stopping argument itself allows unequal temperatures.

### Removing the exceptional points and times

Momentum reversal intertwines the equilibrium adjoint and forward generators, preserving both shell and central cold set. Thus for every $0\le s\le aR^8$, with $u(s,x)=P_s(x,B_R)/\rho(B_R)$,
$$
 \int_{|p_3|\le R/3} u(s,x)\rho(dx)
 =\Pr_{\rho(\cdot\mid B_R)}(|p_3(s)|\le R/3)
 \le C e^{-c R^\epsilon}.
$$

Take a relatively compact open neighborhood U of K. On $D=(-1,1)\times U$ every integrable distributional solution of $(\partial_s-L)v=0$ satisfies
$$
 \sup_{\{0\}\times K}|v|\le C_K\|v\|_{L^1(D)}
$$
in its smooth representative. Indeed the forced endpoint momentum fields, commuted with the space-time drift, give endpoint angles. Repeated angle differentiation of the force and bond nondegeneracy propagate the momentum and angle directions along the chain as in Section 4 of #4993. The drift adds time. Hörmander's sum-of-squares theorem therefore gives interior smoothness. The kernel in $L^1(D)$ is closed by testing against compactly supported functions. Restriction of smooth representatives to the compact slice has closed graph into $C(K)$, since the inclusion of that kernel into $C^\infty(D)$ already has closed graph by uniqueness of distributional limits. Apply the closed graph theorem first to this Fréchet space inclusion.

This applies to the actual transition functions at all positive times. For instance approximate the shell indicator by bounded smooth cutoffs converging off the shell boundary. Smooth data give the backward equation by the stochastic flow (all positive-order drift derivatives bounded), and dominated convergence gives the distributional equation since the transition law has a density at positive times by the same bracket condition. The actual function is jointly continuous there by weak continuity of the laws and zero boundary mass. Translate the cylinder to each s in the asserted interval. Its spatial closure lies inside the cold set for large R and the Gibbs density there has a fixed positive minimum. Integrating the previous estimate over the cylinder proves depletion with $\eta=\epsilon$.

Finally put $R=((t+2)/a)^{1/8}$. Testing on the shell gives a lower bound $(1-o(1))\rho(B_R)$ uniformly on K. Since $\log\rho(B_R)=-R^2/(2T)+o(R^2)$, this gives the assertion without exceptional starting points or interpolation between a sparse sequence of times.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
