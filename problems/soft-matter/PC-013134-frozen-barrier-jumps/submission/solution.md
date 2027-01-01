# PC-13134 · Why an isobaric jump intercept can be arbitrary and how to bound it with pressure-bracketed jumps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental separation of the microscopic prefactor and the activation barrier in molecular glass formers](https://openrsi.foundation/openrsi-physics/commons/p/PC-013134/)

**Partial result**

Even perfectly straight jump plots with a common intercept can give the wrong attempt time if an isobaric volume correction is unconstrained. I give an exact ambiguity preserving every measured jump and an isovolume reconstruction with bounded curvature, finite jump lever arm and a common-intercept feasibility test. A short observation alone need not identify an alpha time.

No molecular liquid was measured here. A quantitative prefactor requires an independently justified structural clock, pressure control, fast temperature equilibration and volume calibration. The intercept is a microscopic attempt time only under the frozen-barrier model.

## A hidden degeneracy on one pressure path

Fix preparation $i$ at temperature $T_i$ and volume $V_i$. Set $x=1/T$ in energy units and $y=\log(\tau/{\rm s})$. Even under the favorable hypothesis
$$
y_i(T,V)=a_i+E_i(V)/T,
$$
a noise-free isobaric experiment may not identify either parameter. Let $V=v_i(T)$ be the fast volume path for frozen structure, strictly monotone. For any constant $d_i$ replace
$$
a_i\mapsto a_i+d_i,\qquad
E_i(V)\mapsto E_i(V)-d_i\,v_i^{-1}(V).
$$
Every point measured on this path, including the equilibrium anchor, is unchanged. A common shift works even when the true attempt times are required to agree across preparations. The ambiguity persists locally under strict positivity constraints for sufficiently small shifts. In particular when $v_i(T)=V_i+\alpha_i(T-T_i)$ and $E_i(V)=E_i(V_i)+b_i(V-V_i)$, the fitted line has intercept $a_i+b_i\alpha_i$ and slope $E_i(V_i)-b_i\alpha_i T_i$. Perfect linearity does not diagnose volume bias.

## Matched jumps

Use fresh equilibrated replicas for every protocol. At each target $T_j$ perform two fast pressure and temperature histories yielding the same frozen structure and volumes $V_-<V_i<V_+$. Measure the *fast* volume, not its long-time equilibrium extrapolation. Assume pressure has no separate effect at fixed structure, temperature and volume. Interpolate the log times with weights $w_-=(V_+-V_i)/(V_+-V_-)$ and $w_+=1-w_-$. If the absolute second volume derivative of $y_i(T_j,V)$ is bounded by $K_j$, the error in the interpolated value is at most
$$
e_j=w_- e_-+w_+ e_++K_j(V_i-V_-)(V_+-V_i)/2.
$$
This is the two-point interpolation remainder plus bounded errors. A volume uncertainty times a bound on the first derivative must be added at each affected point. Independent curvature information or a justified bound is essential. A direct isochoric jump avoids the interpolation term. Reversing the pressure and temperature order and testing reproducibility at matched final conditions checks whether the assumed frozen structure is adequate.

## One finite test of linearity, preparation independence and absolute scale

For each preparation form intervals $[l_j,u_j]$ for $y(T_j,V_i)$ using simultaneous errors. Include the equilibrium time at $T_i$ if known. With $x_j=1/T_j>0$, the exact identified set for a proposed intercept $a$ is
$$
\max\left(0,\max_j\frac{l_j-a}{x_j}\right)
\le E_i(V_i)\le
\min_j\frac{u_j-a}{x_j}.
$$
Compare every lower bound with every upper bound. These are scalar linear inequalities in $a$, hence give an interval $A_i$ even with unequally spaced jumps. Empty $A_i$ rules out a nonnegative temperature-independent barrier at that preparation within errors. A common prefactor is feasible exactly when $\bigcap_i A_i$ is nonempty. This is an existence statement, not a significance test without error coverage. For intercept interval $[A,B]$, the prefactor interval is $[e^A,e^B]$ seconds. For sharp preparation-specific barrier limits take the lower envelope bound at $B$ and upper bound at $A$, since both decrease. No fit to the equilibrium temperature dependence is used.

Two matched jumps at $T_i(1\pm\delta)$ with independent bounded log errors of size $e$ give worst-case intercept error exactly $e/\delta$ by extrapolating the line to $x=0$. The two error signs can attain it. For a two-percent excursion, even $0.05$ log-time error permits $2.5$ log units, over a factor ten. For a measured vibrational time $t_v$, compare the interval for $a-\log(t_v/{\rm s})$ to zero and to $\log(2.4\times10^{-3})$ separately. The latter ratio is the simulation benchmark in the problem. Compare to extrapolated molecular fit times in the same absolute units and propagate uncertainty in $t_v$.

## A second identifiability issue before regression

A short post-jump trace that has not reached its alpha criterion does not by itself give that time. For example a normalized decaying response with value $C(t_w)>e^{-1}$ at the last frozen time can be continued beyond $t_w$ by exponentials of arbitrary decay rates. The same prefix then gives arbitrarily different $1/e$ times. Smooth continuations with a short transition layer preserve this obstruction.

One operational solution *conditional on a tested clock* is to calibrate the initial normalized response $C(t)=F_i(t/\tau)$ on matched reference histories. Require a strictly monotone segment and upper and lower envelope functions covering temperature and pressure dependence of the shape. If $u_-\le t/\tau\le u_+$ follows by inverting those envelopes with response error, use $[t/u_+,t/u_-]$ for the time. Intersect bounds from different early times. Near a flat plateau $u_-$ may be zero and there is no finite upper estimate. Disagreement across frequencies or early time windows rejects the clock. A robust experiment must pass this step before an apparently precise intercept can be interpreted.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013134/)

- [Local barriers and cooperative relaxation](https://doi.org/10.1073/pnas.2400611121)
- [Glass-transition tests](https://doi.org/10.1063/5.0358961)
