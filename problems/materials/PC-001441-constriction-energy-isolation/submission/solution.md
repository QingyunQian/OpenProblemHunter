# PC-1441 · How large a constriction core would let a 20 percent fault-energy drop explain hydrogen suppression?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is stacking-fault energy reduction sufficient to suppress cross-slip in austenitic steel?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

**Partial result**

At 300 K and zero applied stress a calibrated line model with a core one tenth of the original ribbon width predicts rate ratios 1.03×10⁻¹¹ to 4.58×10⁻¹⁰. Matching the reported hydrogen barrier of 3.5 eV by this mechanism alone would require a core at least 44.89% as wide as the original ribbon. I prove monotonicity and give thresholds for both hydrogen contents.

This compares activation barriers on the same scale under a fixed-prefactor, fixed-elasticity hypothesis. The atomistic reference is used for calibration and comparison, not as a measurement of a zero-stress 300 K rate. Core structure, solute binding and post-constriction success remain independent uncertainties.

## A fixed-stress counterfactual

Consider Fe$_{0.70}$Ni$_{0.11}$Cr$_{0.19}$ at 300 K, with both applied Escaig and glide stresses zero. Count stochastic cross-slip transfers in either direction, not a net drift. Take an isolated long screw and suppose that reaching separation $w_c$ at one point is rate limiting. Hold the subsequent success probability, attempt frequency, elastic constants and **absolute** core separation fixed. Only the stacking-fault energy $\gamma$ is reduced to $0.8\gamma$. The 2025 atomistic study listed below reports approximately 1.7–2.0 eV for constriction without hydrogen and 3.5 and 4.2 eV at 0.5 and 1 atomic percent H. I use the first interval as a sensitivity calibration, leaving both hydrogen results out of the fit.

Use the separation field $w(s)$ with effective gradient stiffness $B$ and repulsive coefficient $K$, both positive. Its excess energy is
$$
 \int_{\mathbb R}\left[\tfrac B2(w')^2+V(w)-V(w_0)\right]ds,\quad
 V(w)=-K\log(w/w_{\rm ref})+\gamma w,\qquad w_0=K/\gamma .
$$
Thus the width increases by 25%. For $w(0)=w_c$ and $w(\pm\infty)=w_0$, the arithmetic-geometric mean bound on each half-line gives the minimum
$$
 E_c=2\sqrt{2BK}\,w_0 J(c),\quad
 J(c)=\int_c^1\sqrt{x-1-\log x}\,dx,\quad c=w_c/w_0 .
$$
The bound is attained by monotone halves obeying $B(w')^2/2=V(w)-V(w_0)$, approaching $w_0$ asymptotically by its quadratic minimum. Interpolating the constrained minima from $w_0$ to $w_c$ gives a path with this maximum. Any path reaching the core pays at least this energy by translating the first hitting point. This establishes the activation cost within this functional.

The unknown prefactor of $J$ cancels. For a baseline barrier $E$,
$$
 R(c)=1.25\,J(0.8c)/J(c),\qquad
 \frac{k_H}{k_0}=\exp[-E(R(c)-1)/(k_BT)] .
$$
This sensitivity has no ambiguity in which branch to invert. Set $u=-\log c$, $F(u)=J(e^{-u})$. Its derivative $e^{-u}\sqrt{u-1+e^{-u}}$ is strictly log concave because $(1+u)e^{-u}<1$. Consequently $F/F'$ increases, as seen by integrating $F'(u-v)/F'(u)$ over $0<v<u$. Hence $F(u+\log 1.25)/F(u)$ decreases. The multiplier increases from 1.25 to infinity as $c$ increases from zero to one.

| Initial core fraction | Barrier multiplier | Rate ratio at 1.7 eV | Rate ratio at 2.0 eV |
|---|---|---|---|
| 0 (limit) | 1.25000 | $7.25\,10^{-8}$ | $3.98\,10^{-9}$ |
| 0.10 | 1.32702 | $4.58\,10^{-10}$ | $1.03\,10^{-11}$ |
| 0.25 | 1.45999 | $7.30\,10^{-14}$ | $3.51\,10^{-16}$ |
| 0.50 | 1.86645 | $1.80\,10^{-25}$ | $7.73\,10^{-30}$ |

Solving $R(c)=E_H/E$ gives $c=0.44893$–$0.56438$ for 3.5 eV and $0.57577$–$0.65377$ for 4.2 eV. Thus even a very strong kinetic suppression need not account for the reported **size** of the barrier increase. For example if microscopy or a core calculation bounds $c\le1/4$, the model reaches at most 2.920 eV. At least 0.580 or 1.280 eV respectively remains. A single common 20% drop and unchanged core also cannot reproduce both distinct barriers at fixed baseline.

The actual zero-stress core fraction and free-energy calibration need to be determined in the same alloy at the same temperature. Dissolved hydrogen can modify core binding, entropy and nucleation of a segment of finite length. A stress-induced change in effective ribbon tension would also change the fractional drop. The numbers quantify the one-parameter intervention and cannot be identified directly with slip-band counts under load.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

- [Hydrogen and cross-slip review](https://link.springer.com/article/10.1007/s10853-017-1978-5)
- [Molecular dynamics barriers for the specified alloy](https://doi.org/10.1016/j.commatsci.2025.113990)
- [Short-range order as another localization mechanism](https://doi.org/10.1016/j.ijsolstr.2025.113662)
