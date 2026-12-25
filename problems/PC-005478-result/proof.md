# A charge-regulated ice-film potential from defect transfer and a quantitative opposite-sign test

Mean-field linear-response solution with explicit matching conditions and basal-facet sensitivity calculation. Actual segregation free energies are needed to assign a unique value to the clean crystal.

After eliminating both surface charges, two capacitances and two signed chemical offsets determine the thickness-dependent electrostatic grand potential. In the worked example changing just the relative sign changes the pressure near one nm from +0.0035 to −37.65 Pa. Even the attractive case deepens the assumed well by only about 1.2 percent.

## Boundary data

Use basal (0001) ice at 273.16 K with pure water in chemical equilibrium. Set bulk water inner potential zero. In a consistent single-ion convention use the same reference species and standard concentration in ice and water. For $`i=\mathrm{H_3O^+,OH^-}`$,

```math
k_BT\log(a_i^w/a_i^I)=\mu_i^{I,0}-\mu_i^{w,0}+q_i\Phi_I.
```

Use intrinsic pair equilibria and bulk electroneutrality in each phase, including any charged defects, to fix the activities and ice bulk potential $`\Phi_I`$. Single-ion shifts must be made together with the compensating potential convention. In water with number densities $`n_i`$ the ideal inverse screening length obeys $`\epsilon\kappa^2=\sum n_iq_i^2/(k_BT)`$.

At interface $`j`$ let a segregation site have states $`l`$ of effective source charge $`q_l`$ (including zero for the empty site). The weights are $`a_l\exp[-(\Delta_l+q_l\psi_j)/(k_BT)]`$, normalized to probabilities, with $`a_l`$ from the chosen reservoir and $`\Delta_l`$ the transfer work to the site at zero diffuse potential. Use an explicit solvent ion potential of mean force from bulk water to the interfacial adsorption layer for the vapor side, or its neutral-pair calibrated electrochemical equivalent. A bare electron-optical vacuum step containing molecular quadrupole terms cannot simply be inserted as $`\psi_j`$. Any fixed short-range dipole jump is included consistently in the transfer work.

For site density $`s_j`$ this gives $`\sigma_j^0=s_j\langle q\rangle_0`$ and $`C_j=s_j\operatorname{Var}_0(q)/(k_BT)`$. Sum independent site classes. Bjerrum segregation can enter via ice-reservoir weights with effective bound charges **or** a polarization jump with normal surface source and differential susceptibility, avoiding double counting in bulk permittivity. An ice half-space with linear screening adds $`\epsilon_I\kappa_I(\Phi_I-\psi_1)`$ to the water-side boundary source after absorbing any compact jump. Incorporate its constant and slope in $`\sigma_1^0,C_1`$. Net boundary conditions are

```math
-\epsilon\psi'(0)=\sigma_1,\quad \epsilon\psi'(h)=\sigma_2,\quad \sigma_j=C_j(V_j-\psi_j),\qquad V_j=\sigma_j^0/C_j.
```

Positive capacitances give a stable regulating response. Vapor has no diffuse reservoir of its own.

## Eliminate the film

Solving $`\psi''=\kappa^2\psi`$ gives boundary potentials $`G\sigma`$ with

```math
G=\frac1{\epsilon\kappa}\begin{pmatrix}\coth u&\operatorname{csch}u\\\operatorname{csch}u&\coth u\end{pmatrix},\qquad u=\kappa h.
```

Minimize $`\sigma^T(G+C^{-1})\sigma/2-V^T\sigma`$ with diagonal $`C`$. The first quadratic includes water field and ionic free energy by integration by parts. Write $`M=(G+C^{-1})^{-1}`$. Relative to separated boundaries,

```math
g_{\rm el}=-V^T[M(h)-M(\infty)]V/2,\qquad
\Pi=-\sigma^TG'(h)\sigma/2,\quad \sigma=MV.
```

This ensemble includes the chemical work of charge regulation. It reproduces the constant stress $`\epsilon(\kappa^2\psi^2-\psi'^2)/2`$ within the film.

## Magnitudes and minimum

Take illustrative intrinsic number densities corresponding to 34 nanomolar each in water, relative permittivity 88, equal effective $`C=0.05`$ F per square metre, $`V_1=5`$ mV and $`V_2=\pm V_1`$. These biases are small relative to the thermal voltage. In the equal-sign and opposite-sign channels respectively put $`y=\epsilon\kappa\tanh(u/2)^{\pm1}`$. Then

```math
g_{\rm el}=V_1^2\left[\frac{C\epsilon\kappa}{C+\epsilon\kappa}-\frac{Cy}{C+y}\right].
```

Use a neutral well $`g_0=-0.10\exp[-(h-1)^2/(2\times0.3^2)]`$ in mJ per square metre with $`h`$ in nm. It models the local minimum scale only. Solve $`g_0'=\Pi`$. The same-sign example shifts the minimum outward by $`3.14\times10^{-9}`$ nm and raises it by $`1.15\times10^{-5}`$ mJ per square metre. Opposite signs shift it inward by $`3.39\times10^{-5}`$ nm and lower it by 0.00120 mJ per square metre. Tiny shifts are model sensitivities, not resolvable lengths. A different neutral stiffness changes the leading shift to $`\Pi(h_0)/g_0''(h_0)`$. The polarity and activity inputs must be measured or calculated for the actual facet.

## Context and sources

The nanometre film and shallow well scales come from arXiv:2509.13221. For context on surface-potential conventions see arXiv:1009.4162. My contribution is the defect-to-capacitance prescription, isolated-surface subtraction and sensitivity of the minimum to the two independent transfer biases. No earlier Commons submission found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5478) · [arXiv 2509.13221](https://arxiv.org/abs/2509.13221) · [arXiv 1009.4162](https://arxiv.org/abs/1009.4162)
