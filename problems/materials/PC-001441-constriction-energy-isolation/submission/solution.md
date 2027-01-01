# PC-1441 · Temperature-matched tests of stacking-fault control of constriction in Fe70Ni11Cr19

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is stacking-fault energy reduction sufficient to suppress cross-slip in austenitic steel?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

**Partial result**

Using the 10 K hydrogen-free barrier 1.7 eV and initial critical spacing 6.7 Å, the approximate 12.5–15 Å width range gives 2.97–3.34 eV after a 20% fault-energy drop. Reaching 3.5 eV requires core fraction 0.5644, close to the uncertain upper end. At 600 K the matched 2.07 to 3.0 eV pair instead needs 0.2397. Neither is a measured 300 K threshold.

The spacing estimate is graphical. A match would test energetic sufficiency only. Hydrogen segregation, a changed critical spacing and temperature-dependent attempt rates are outside the counterfactual.

## A fixed-stress counterfactual

Consider Fe$_{0.70}$Ni$_{0.11}$Cr$_{0.19}$ at 300 K, with both applied Escaig and glide stresses zero. Count stochastic cross-slip transfers in either direction, not a net drift. Take an isolated long screw and suppose that reaching separation $w_c$ at one point is rate limiting. Hold the subsequent success probability, attempt frequency, elastic constants and **absolute** core separation fixed. Only the stacking-fault energy $\gamma$ is reduced to $0.8\gamma$. Below I use the two temperature-specific controls separately. The zero-stress 300 K example is purely illustrative.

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

## Matched calibrations

Use the open manuscript, Fig. 4 and pp. 9–10. At **10 K**, the hydrogen-free critical spacing is 6.7 Å. I use roughly 12.5–15 Å as a sensitivity bracket for the equilibrium separation from the near-zero-energy region of panel (a). This is a graphical proxy, not a measured confidence interval or an identification of the line model with the atomistic reaction coordinate. It gives $c=0.447$–$0.536$. The baseline is **1.7 eV**. The resulting 2.967–3.343 eV falls just short of 3.5 eV at 0.5 atomic percent H. Solving the inverse problem gives $c=0.56438$, or $w_0=11.87$ Å. At 12 Å one already obtains 3.465 eV. A modest change in the graphical proxy could therefore bring the 0.5% result into reach. For 1% H the reported 4.2 eV requires $c=0.65377$, or 10.25 Å, substantially farther from the bracket. Moreover the reported critical separations with H are 5.1 and 6.6 Å. The calculation deliberately freezes this quantity at 6.7 Å to isolate one mechanism.

At **600 K**, use the authors' peak-based estimates 2.07 eV without hydrogen and 3.0 eV at 0.5%. These require $c=0.23966$. The scatter between the apparent critical spacing of 5.0 Å and the higher energy near 5.8 Å matters. For orientation, using either 5.0/13 or 5.8/10 as a hypothetical core fraction gives 3.38 or 4.38 eV respectively. Both exceed 3.0 eV. The one-parameter mechanism can thus be large enough at this temperature, without constituting a quantitative fit. The paper does not resolve the 1% barrier there. Hydrogen redistribution at the higher temperature also limits comparison.

At **300 K**, neither calibration applies directly. To display the rate sensitivity at zero stress take a hypothetical $E=1.90$ eV and $c=0.45,0.50,0.55$. The ratios are $9.80\,10^{-25},2.21\,10^{-28},5.66\,10^{-33}$ respectively. These are sensitivity scenarios, not an interpolation of barriers or an inferred room-temperature rate. A material prediction needs same-temperature free energies and spacings, the prefactor and a check of post-constriction success.

## Sources

- [Open manuscript of the 2025 study, Fig. 4 and pp. 9–10](https://www.osti.gov/pages/servlets/purl/3403529)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001441/)

- [Hydrogen and cross-slip review](https://link.springer.com/article/10.1007/s10853-017-1978-5)
- [Molecular dynamics barriers for the specified alloy](https://doi.org/10.1016/j.commatsci.2025.113990)
- [Short-range order as another localization mechanism](https://doi.org/10.1016/j.ijsolstr.2025.113662)
