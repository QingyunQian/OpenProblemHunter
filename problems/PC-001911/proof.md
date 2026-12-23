# A two-temperature conductivity contrast that bounds the width of a bulk energy filter

[PC-1911 · Sharp electron-energy filtering at barriers in three-dimensional bulk thermoelectrics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1911) · Partial result

## Energy resolution

In an elastic transport window write the bulk conductivity as a convolution of the transport distribution with $`K_t(x)=\mathrm{sech}^2(x/2t)/(4t)`$, $`t=k_BT`$. The smooth part includes density of states, velocities and bypass. Model the excess transport rise as a nonnegative derivative measure $dJ$ of total mass $A$ on top of an unknown background $B$. Use consistent units throughout the sweep.

At a trial edge energy $E$ take the following contrast of derivatives with respect to chemical potential,

$$
D=4t[\sigma'_t(E)-\sigma'_{2t}(E)].
$$

It cancels every quadratic $B$ since both kernels have zero first moment. If $`|B'''|\le M`$, couple a logistic random variable $X$ of scale $t$ with $2X$. The even part of $`B'(E+x)`$ has derivative bounded by $`M|x|`$. Integrating from $`|X|`$ to $`2|X|`$ and using $E X^2=\pi^2t^2/3$ bounds the background magnitude by $2\pi^2 M t^3$. Equivalently this variance follows by integrating the Fermi derivative twice via its alternating exponential series on the positive half-line. Add any experimental error in the contrast to get a total budget $\eta$.

The filter contributes $`\int H((u-E)/t)dJ(u)`$ with

$$
H(y)=\mathrm{sech}^2(y/2)-\tfrac12\mathrm{sech}^2(y/4).
$$

For $`v=\mathrm{sech}^2(y/4)`$ this is $`v^2/(2-v)^2-v/2`$, convex on $`[0,1]`$. Thus its maximum is $1/2$, and it is nonpositive beyond $`|y|=4`$ (evaluate the endpoints for $`0\le v\le\mathrm{sech}^2(1)`$). Consequently

$$
J([E-4t,E+4t])\ge2(D-\eta)_+.
$$

A stronger test for a diffuse rise uses the positive part of the kernel. If $dJ/du\le A/W$, then $`D-\eta\le At\int H_+ /W`$. The positive part is supported between the two roots $`\pm y_0`$ with $v=3-\sqrt5$ and its integral is $`4[\tanh(y_0/2)-\tanh(y_0/4)]`$. A measured positive lower contrast therefore gives a ceiling on $W$.

For a step exactly at the trial energy $D=A/2$ in the ideal background model. An arbitrarily narrow smooth crossover can approximate it. The stated inequalities separate finite width classes without requiring discontinuity. Chemical-potential-dependent microstructure, temperature-dependent inelastic changes and derivative estimation errors must be bounded in $\eta$ or the comparison loses validity.

## Scope

This is a transport diagnostic with a frozen transport distribution, calibrated sweep and bounded background curvature. It does not demonstrate fabrication or infer the microscopic scattering rate from conductivity alone.

## Sources

- [Garmroudi et al., Energy filtering-induced ultrahigh thermoelectric power factors in Ni3Ge](https://arxiv.org/abs/2501.04891)
