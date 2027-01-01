# PC-5783 · A closed two-layer accretion model with separate coronal circulation and wind torque

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Partition of accretion-disk angular momentum transport between local MRI turbulence, mesoscale coronae, and large-scale jets](https://openrsi.foundation/openrsi-physics/commons/p/PC-005783/)

**Partial result**

Given a two-layer Keplerian closure, I solve the radial flux and interface budgets by quadratures. A scale-free conditional example allows coronal inflow with small wind loss and reversal of the radial magnetic torque at outward stress. Thickness, flux, cooling and boundary data alone have not determined the transport coefficients.

The results concern the specified averaged closure. Its transport coefficients and field inclinations require independent calibration. They are not claimed to follow universally from disk thickness and net flux. This is a Newtonian wind model with no relativistic spine.

## Control volumes

Take a steady axisymmetric average on $R_i<R<R_o$, $j=\sqrt{GMR}$, $H=hR$ and $c_s=h\sqrt{GM/R}$. Fix rapid cooling enforcing this temperature, a weakly magnetized MRI-active disk $|z|<H$, and a conducting corona $H<|z|<bH$ with $b>1$. Assume the same reference $j$ in both, retaining deviations in the stress. No separate jet crosses the inner axial boundary. For any graph $z=z_s(R)$ the upward flux per unit radius of a cylindrical current $F$ is $2\pi R(F_z-z_s'F_R)$. Sum the two sides with outward signs. Thus a flared surface does not label radial motion as vertical transport.

Let $M_d,M_c$ denote **inward** mass currents and $G_d,G_c$ outward radial stress torques. The outward total angular currents are
$$
F_d=G_d-jM_d,\qquad F_c=G_c-jM_c .
$$
The radial stress is the vertical integral of $\langle\rho v_R(v_\phi-j/R)-B_RB_\phi/4\pi\rangle$ times $2\pi R^2$. Define $m$ as mass per unit radius leaving the disk into the corona and $w$ escaping both layers. Define $I,W$ as angular currents per radius *in excess of* $jm,jw$ across those same surfaces. Stationarity gives
$$
M_d'=m,\quad M_c'=w-m,\quad F_d'=-(jm+I),\quad F_c'=jm+I-jw-W.
$$
Therefore
$$
j'M_d=G_d'+I,\quad j'M_c=G_c'+W-I,\quad
j'M_{\rm tot}=G_d'+G_c'+W.                                    \tag{1}
$$
In particular neither $I$ nor the matter term $jw$ is to be added again to the total driving torque.

## A prescribed closure

Here $A,q,u,\Lambda,\alpha$ are constitutive inputs. Conservation determines the consequences of their choice. Changing a stress or loading prescription while retaining the same large-scale boundary data need not preserve those consequences. Predicting these inputs from vertical transport, magnetic geometry and thermodynamics remains an independent part of the disk problem.

Prescribe vertical flux density $B_z=B_i(R/R_i)^{-p}$, so the annular flux is $2\pi\int R B_z dR$. Hold this profile externally in the steady problem. Use a short-scale stress closure $G_d=2\pi R^2\alpha\Sigma_d c_s^2$ with constant positive $\alpha$. A measurable scale convention is to average azimuthally and split Maxwell products by Fourier modes with wavelength above and below $H$ (count the mean as large). Integrated cross terms vanish by orthogonality. Here take disk transport to be the short component including Reynolds stress, and corona and surface transport the coherent magnetic component. Define $S=R^2 B_z^2$ in Gaussian units and take
$$
G_c=A h R S,\qquad W=qS,\qquad I=uS,\qquad w=\frac{qS}{(\Lambda-1)j}.
$$
These follow for mean coronal stress $A B_z^2/[4\pi(b-1)]$ across total thickness $2(b-1)H$, outward magnetic shear stresses $q B_z^2/4\pi$ and $u B_z^2/4\pi$ per face including the slope correction, and escaping specific angular momentum $\Lambda j$. Here $A,q,u$ are independently specified magnetic pitch and stress parameters, $q>0,\Lambda>1$. For example $q$ is the measured or imposed negative product of projected poloidal and toroidal fields divided by $B_z^2$ at the outer faces. A wind lever arm $\Lambda$ fixes loading, not the interface mass current.

Given $M_i$ and inner torque $G_{di}$,
$$
M_{\rm tot}=M_i+\int_{R_i}^R w\,dr,\qquad
G_d=G_{di}+\int_{R_i}^R(j'M_{\rm tot}-W)\,dr-G_c(R)+G_c(R_i).
$$
Recover $\Sigma_d$ by the disk closure, $M_c=(G_c'+W-I)/j'$, $M_d=M_{\rm tot}-M_c$ and $m=M_d'$. This determines both radial currents above, plus
$$
F_{\rm esc}(R_i,R)=\int_{R_i}^R\frac{\Lambda}{\Lambda-1}qS\,dr
=F_d(R_i)+F_c(R_i)-F_d(R)-F_c(R).
$$
Outer mass supply must match the solution. Reject parameters giving negative surface density or inconsistent magnetization, and require suborbital drift for the Keplerian approximation. A prescribed coronal column can be used to check the latter. Rapid cooling removes the need to infer $h$ from a heating balance.

## Scale and channel tests

At any radius with $M_{\rm tot}>0$, the signed driving fractions from the coherent radial field and wind are
$$
f_c=\frac{(3-2p)Ah S}{j'M_{\rm tot}},\qquad
f_w=\frac{q S}{j'M_{\rm tot}},\qquad f_{\rm local}=1-f_c-f_w .
$$
For $p>3/2$ the radial magnetic stress is outward but its gradient opposes inflow. The wind-to-corona driving ratio is $q/[(3-2p)Ah]$ away from a zero gradient. Relative to a disk torque of logarithmic slope $s_d$, the wind-to-local ratio is $q S R/(s_d G_d)$, enhanced in a thinner disk at fixed $\Sigma_d,B_z,\alpha,s_d$. Neither ratio is a universal function of $h$ alone.

For an explicit scale-free test choose $p=1$, so $S$ is constant, and $M_i=2q S R_i/[(\Lambda-1)j_i]$. Then $M_{\rm tot}=2q S R/[(\Lambda-1)j]$, $f_w=\Lambda-1$, $f_c=Ah(\Lambda-1)/q$. A small $\Lambda-1$ models a strongly loaded outflow which can require external heating to escape. For a cold unbound wind use $\Lambda>3/2$ or a different flux slope. One can instead set $p=5/4-\xi/2$ with $0<\xi<1$, $M_i=q S_i R_i/[\xi(\Lambda-1)j_i]$. Then $M_{\rm tot}\propto R^\xi$ and
$$
f_w=2\xi(\Lambda-1),\quad f_c=(1/2+\xi)Ah f_w/q,\quad
M_c/M_{\rm tot}=f_c+f_w-u f_w/q.
$$
For $\xi=1/40,\Lambda=2,Ah/q=2$ the first two fractions are $0.05$ and $0.0525$. With $u/q=-17.95$ the corona carries all the inward mass, while local stresses drive $0.8975$ of the net accretion. A negative interface torque transfers angular momentum back to the disk. Take, for example, $h=0.05,q=0.01,A=0.4$ and positive disk torque proportional to $R^{1/2+\xi}$ fixed by (1). The implied column grows as $1/\alpha$, allowing weak disk magnetization. This example separates mass location from the origin of its torque. [Zhu and Stone](https://arxiv.org/abs/1701.04627) likewise report strong coronal accretion with small wind torque. The parameters here illustrate the budget and are not fitted to their run.

For simulation tests measure the three field products, loading, and the short-scale stress coefficient independently, then predict the mass circulation and compare the integrated identity on several choices of $b$. Nonzero residuals isolate missing terms such as storage, correlated surface matter flux or a radial large-scale component inside the disk.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005783/)

- [Transport question](https://arxiv.org/abs/2009.08057)
- [Coronal structure](https://arxiv.org/abs/2304.06067)
- [Zhu and Stone, net vertical flux](https://arxiv.org/abs/1701.04627)
