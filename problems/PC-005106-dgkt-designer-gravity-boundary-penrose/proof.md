# PC-5106 · An entropy crossover and a normalization obstruction in a boundary proxy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5106) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11006#issuecomment-8173851777) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-005106-dgkt-designer-gravity-boundary-penrose)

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

## Operator convention and an overdetermined calibration

Take AdS radius one and a canonical scalar in $(8\pi G)^{-1}\int\sqrt{-g}\,[R/2-(\nabla\phi)^2/2-V]$. The two falloffs of a field of mass squared $-2$ have dimensions one and two. In alternate quantization the order parameter of the dimension-one scalar operator is proportional to $\alpha$, with undeformed source proportional to $\beta$. The bulk boundary condition is $\beta=f\alpha^2$. The dimension-one Hubbard–Stratonovich field $\sigma$ at the leading critical Gross–Neveu saddle is our proxy. This is a model identification. Fix the orientation of the proxy to agree with $\alpha$.

Define $A_2$ as the coefficient of the quadratic term in the homogeneous vacuum energy near zero order parameter, $A_3$ as the leading coefficient of its absolute cube at large amplitude if this limit exists, and $c_{\rm th}=\lim S(T,0)/T^2$. All are for the **whole** unit two-sphere. Use the reference energy zero at the origin.

* In the model the proof above gives $A_2=N$, $A_3=4N/3$. Integrating the massless sum uses $\int_0^\infty y^2/(e^y+1)\,dy=3\zeta(3)/2$ and gives $e_{\rm th}\sim12\zeta(3)T^3$. Thus $c_{\rm th}=18\zeta(3)N$.
* On the gravitational side adopt the zero-finite-trace-counterterm convention at $f=0$. For a static regular branch the variation of the renormalized Dirichlet functional per unit time is $-\beta\,d\alpha/(2G)$. Indeed the outward Euclidean scalar momentum plus the divergent counterterm yields $r^2[(1+r^2)\partial_r\phi+\sqrt{1+r^2}\phi]\,\delta\phi\to-\beta\,\delta\alpha$, times $4\pi/(8\pi G)$, with boundary metric fixed. The mixed variational functional adds $f\alpha^3/(6G)$ to enforce the stated boundary condition. At linear order the static regular solution of $(r^2(1+r^2)\phi')'=-2r^2\phi$ is proportional to $\arctan(r)/r$. Thus $\beta=-2\alpha/\pi$, giving $A_2^{\rm grav}=1/(2\pi G)$. If a regular branch has asymptotic $\beta=-s_c\alpha|\alpha|+o(\alpha^2)$ at large $|\alpha|$, integration would give $A_3^{\rm grav}=s_c/(6G)$. This asymptotic is an assumption, with no numerical value imposed. For the uncondensed Schwarzschild–AdS branch, $T=(1+3r_h^2)/(4\pi r_h)$ and $S=\pi r_h^2/G$ give $c_{\rm th}^{\rm grav}=16\pi^3/(9G)$.

Matching both absolute cubic coefficients after rescaling the field would give $\lambda=f/s_c$ by taking the ratio of signed to absolute cubic terms. This was an **assumed calibration** in the previous calculation. With the equally unverified assignment $\lambda=f$ the model has no entropy gain even at $f=1$. Neither matching predicts the DGKT transition.

There is a stronger test which needs no large-field bulk scan. Impose the two small-field and thermal normalizations above, and set $\sigma=b\alpha$, $b>0$. For a fraction $p$ of identical active flavors and free spectator flavors, the thermal normalization fixes $N$ as above, while $pNb^2=1/(2\pi G)$. Match the signed deformation term $(4/3)pN\lambda b^3=f/(6G)$. The predicted crossover in bulk units is then
$$
 \lambda=f/f_*,\qquad f_*=8GpNb^3
 =\frac{9\sqrt{\zeta(3)}}{\pi^3\sqrt p}.
$$
Equivalently the field-normalization invariant $A_3\sqrt{c_{\rm th}}/A_2^{3/2}$ equals $4\sqrt{2\zeta(3)/p}$. For $p=1$, $f_*<4/5$, contradicting the desired pattern already at the known safe endpoint. A rescaling of the scalar alone cannot fix this mismatch. For $F=9\sqrt{\zeta(3)}/\pi^3$, the two tests require
$$F^2<p\le(F/0.8)^2.$$
Indeed below crossover the active vacuum costs energy and the thermal entropy at fixed energy decreases as the active mass grows, even after allowing energy exchange with spectators. Above crossover the active sector alone makes the entropy unbounded while spectators can remain unexcited. The interval is necessary and sufficient for the two inequalities in this leading proxy. It gives no evidence for such a sector in the actual compactification. The known bulk cases are from [Engelhardt and Nally, §6.4](https://arxiv.org/abs/2611.21722). The earlier gravitational scan failed a repeat check and is not used. I retain no previous branch uniqueness claims.


## Scope of the conclusion

Partial boundary-model test in alternate quantization. The former λ=f/s_c identification was assumed. A free spectator extension can fit both tests only in a derived interval. The microscopic bulk interpretation remains open.

[Sources and reproduction](README.md)
