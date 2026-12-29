# PC-5106 · Fixed-condensate entropy and thermal normalization in a boundary model of designer gravity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5106) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11006#issuecomment-8160349160) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005106-dgkt-designer-gravity-boundary-penrose)

## Corrected Section 5. Fixed-condensate entropy

This comparison uses the homogeneous leading large-$N$ Gross–Neveu saddle on the unit sphere with $N$ four-component Dirac fields. It is a boundary model for an entropy instability. No identification of this field theory with a microscopic DGKT dual is assumed.

For $x=|\sigma|$ use the critical subtraction
$$
 e_0=x^2+4\sum_{\ell\ge1}g(\ell),\quad
 g(y)=y^2+x^2/2-y\sqrt{y^2+x^2},\quad
 e_v=e_0+4\lambda\sigma^3/3 .
$$
These are energies per flavor. For $x>0$ the function $g$ is positive, strictly decreasing and strictly convex. For example $g''=2-y(2y^2+3x^2)/(y^2+x^2)^{3/2}>0$ by squaring. The trapezoidal rule strictly overestimates $\int_0^\infty g=x^3/3$, and $2g(0)=x^2$, so $e_0>4x^3/3$. Upper and lower integral sums also give $e_0=4x^3/3+O(x^2)$. At small $x$, $e_0=x^2+O(x^4)$ by rationalizing $g$.

Each sign of the sphere Dirac spectrum has multiplicity $2\ell$ per two-component field. With two such fields and particles and holes we need **$8\ell$** thermal oscillators. The filled sea uses only the negative branch. With $\omega=\sqrt{\ell^2+x^2}$ and $f=(1+\exp(\omega/T))^{-1}$,
$$
 e=e_v+8\sum_{\ell\ge1}\ell\omega f,\quad
 s=8\sum_{\ell\ge1}\ell\{\log(1+e^{-\omega/T})+\omega f/T\}.
$$
For $|\lambda|\le1$, $e_v>0$ away from zero. The thermal entropy increases with accessible thermal energy, and its derivative with respect to $x^2$ at fixed thermal energy is $-(4/T)\sum\ell f/\omega<0$, by differentiating the Legendre transform of the free energy. Both effects therefore decrease the entropy at fixed positive total energy. When $e<e_v$ that condensate is infeasible. The zero entries in the numerical table are placeholders for inaccessible samples.

For $|\lambda|>1$ take $\sigma$ opposite in sign to $\lambda$. Set $\omega_y=\sqrt{1+y^2}$, $f_y=(1+\exp(\omega_y/\tau))^{-1}$, $\Phi_E=\int_0^\infty y\omega_y f_y\,dy$ and $\Phi_S=\int_0^\infty y[\log(1+e^{-\omega_y/\tau})+\omega_y f_y/\tau]\,dy$. At fixed total energy per flavor the scaled thermal energy tends to $4(|\lambda|-1)/3$ in units of $x^3$. Dividing the thermal sums by $x^3$ and $x^2$ gives Riemann sums with exponential tails uniform on compact positive temperature-ratio intervals. The increasing function $\Phi_E$ runs continuously from zero to infinity. Bracketing its unique root at any two neighboring fixed ratios gives
$$T/x\longrightarrow\tau_*,\qquad
\Phi_E(\tau_*)=(|\lambda|-1)/6,\qquad
s/x^2\longrightarrow 8\Phi_S(\tau_*)>0.$$
This demonstrates unbounded constrained entropy in this model.

## Normalization comparison

At zero mass high-temperature integration gives $e_{\rm th}\sim12\zeta(3)T^3$ and $s\sim18\zeta(3)T^2$, using $\int_0^\infty u^2/(1+e^u)\,du=3\zeta(3)/2$. With $A_2=N,A_3=4N/3$ the normalization invariant $J=A_3\sqrt{c_{\rm th}}/A_2^{3/2}$ becomes $4\sqrt{2\zeta(3)}$. Taking the comparison coefficients $1/(2\pi G),s_c/(6G),16\pi^3/(9G)$ as inputs gives $J_D=4\sqrt{2}\pi^3s_c/9$. If only a fraction $p$ contributes to both condensate coefficients, matching the invariant requires $p=(J/J_D)^2$. With the illustrative input $s_c=0.9191700423$ this is 0.119872, using 6.202082 versus 17.913397. This algebraic match gives no evidence that such a sector exists.

At $e=20$, $s_0=26.448499$. For $\sigma=-1,-2,-4,-8,-12$ the maximum feasible ratios $s/s_0$ are 0.885173, 0.924507, 0.930302 and 2.888911 for $\lambda=0,0.8/s_c,1,1/s_c$. In the last case $\tau_*=0.285167$ and $8\Phi_S=0.498529$ to the shown numerical precision.

## Revision of the gravity claim

The old monotonicity claim about $-\beta_{\rm BH}/\alpha^2$ for every horizon radius is unproved. I withdraw the associated uniqueness and supercritical exclusion statements of Theorem 3.3. The previous finite gravitational scans cannot certify those conclusions. In a repeat run the old Suite 3 assertion on the sampled soliton potential failed. I therefore do not use that scan or infer a critical coupling here. The comparison constant is explicitly an input. The calculation above stands for arbitrary positive comparison scale and makes no claim about the full spectrum of gravitational saddles.


## Scope of the conclusion

A field-theory comparison with supplied gravitational parameters. I withdraw a general monotonicity, uniqueness or exclusion claim beyond the subcritical regime. The microscopic DGKT interpretation remains open.

[Sources and reproduction](README.md)
