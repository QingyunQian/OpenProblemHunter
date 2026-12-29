# Finite-beta and thermal tests of the 25-second flare sausage interpretation

## Answer in a specified loop model

At the nominal 7 Mm diameter a uniform 10 MK cylinder of ionized hydrogen fails a period test before thermal driving is invoked. Its trapped adiabatic fundamental fast sausage period cannot exceed **17.24 s** at 30 Mm length. For an example satisfying the density, contrast and exterior-field constraints the fully coupled period is **15.35 s** and the amplitude exponent is **$-0.00483\ {\rm s}^{-1}$** for constant heating per unit mass. The five heating prescriptions tested below all damp this branch. At the larger radius needed in this model to recover a 25 s period, the nominal density still gives strong damping. A formal change to growth is possible at much higher density or weaker transport. The observations in the question alone do not fix a single damping rate.

## Equilibrium and frequency test

Use the straight-cylinder approximation to the semicircle, $L=30$ Mm, fundamental $k=\pi/L$, radius $R=3.5$ Mm. This is the usual standing-wave approximation with reflected axial harmonics, neglecting end layers, curvature and stratification. Use a step in density with uniform axial fields, no background flow, $n_i=5.4\,10^{16}$ m$^{-3}$ initially, $T_i=10$ MK and $T_e=2$ MK outside. Here subscripts $i,e$ label interior and exterior. With $\rho=m_p n,\ p=2nk_BT$ and $\gamma=5/3$, take internal Alfvén speed $v_i=250$ km/s and contrast $X=\rho_i/\rho_e=60$. Total pressure balance fixes
$$
 v_e^2=X(v_i^2+4k_BT_i/m_p)-4k_BT_e/m_p.
$$
This gives $v_e=4847$ km/s. Setting it equal to the observational lower bound while choosing unrelated gas and magnetic pressures could violate equilibrium.

For a trapped ideal fast body wave with phase speed above both internal characteristic speeds and the external sound speed, but below $v_e$, the exterior pressure is proportional to $K_0$ with negative radial log derivative. The internal pressure is proportional to $J_0(m_i r)$. Continuity of displacement requires **opposite signs** of the two log derivatives since $\omega^2-k^2v_A^2$ has opposite signs. Below the first positive zero $j_{0,1}=2.40482556$ of $J_0$, its log derivative is negative, which is impossible. Thus $m_i R>j_{0,1}$. For the fast branch the ideal magnetosonic phase speed along the full wavevector is at least $c_s=\sqrt{\gamma p_i/\rho_i}$. It follows that
$$
 P<\frac{2\pi}{c_s\sqrt{k^2+j_{0,1}^2/R^2}},
\qquad
 R>\frac{j_{0,1}}{\sqrt{(2\pi/25)^2/c_s^2-k^2}}
 \quad\text{if }P=25\ {\rm s}.
$$
The bounds are 17.2344 s and 5.1435 Mm respectively. Replacing the mean particle mass by $0.6m_p$ increases the period bound only by $\sqrt{1.2}$. The result applies to the ideal trapped branch. The calculations below separately allow complex frequencies and an outgoing exterior. A cold-plasma cutoff argument would miss this thermal restriction.

## Coupled linear dispersion

Use $\exp(ikz-i\omega t)$, so positive $\mathrm{Im}\,\omega$ means growth. Interior equilibrium heating and radiative cooling are equal to $H_0=n_i^2\Lambda_0$. Let their volumetric perturbations follow the local powers $\rho^a T^b$ and $\rho^2T^c$. Use $\Lambda_0=3\,10^{-36}$ W m$^3$ as a fiducial hot loss normalization, exploring a factor of two and $c=\pm0.5$. This specifies local derivatives, without claiming a measured loss curve. Include field-aligned conductivity $\kappa=10^{-11}T^{5/2}$ and compressive viscosity $\eta=10^{-17}T^{5/2}$ in SI with temperature in K. The conductivity is a rounded classical value. Treat the cooler, more tenuous exterior as ideal and allow outgoing waves there. Transverse conduction, shear viscosity, boundary conversion and direct magnetic dependence of the heating are outside this model.

Put $D=r^{-1}(rv_r)'$, $Z=ikv_z$, $S=D+Z$, $x=\rho_1/\rho=S/(i\omega)$ and $y=p_1/p$. Then $T_1/T=y-x$. Define
$$
 r_H=(\gamma-1)H_0/p,\quad
 A=(a-2)r_H,\quad B=(b-c)r_H-(\gamma-1)\kappa Tk^2/p.
$$
The energy equation $-i\omega(y-\gamma x)=Ax+B(y-x)$ implies
$$
 p_1=\rho G S/(i\omega),\quad
 G=\frac{p}{\rho}\frac{i\gamma\omega+B-A}{i\omega+B}.
$$
The parallel compressive stress has $\sigma_{rr}=\sigma_{\phi\phi}=\eta(D-2Z)/3$ and $\sigma_{zz}=-2\sigma_{rr}$. Let $q=i\omega\eta/(3\rho)$. The parallel momentum equation gives
$$
 Z=\frac{k^2(G+2q)D}{\omega^2-k^2(G-4q)}.
$$
The perturbation of total normal pressure is $P_1=p_1+B_0 B_{1z}/\mu_0-\sigma_{rr}$ with $B_{1z}/B_0=D/(i\omega)$. Substitution yields
$$
 P_1=\frac{\rho D}{i\omega}F,\qquad
 F=G+v_A^2-q+\frac{k^2(G+2q)^2}{\omega^2-k^2(G-4q)} .
$$
Radial momentum gives $P_1'=i\rho(\omega^2-k^2 v_A^2)v_r/\omega$. Thus $P_1$ obeys the order-zero radial Bessel equation with $m^2=(\omega^2-k^2v_A^2)/F$. In the exterior set $q=0,\ G=\gamma p_e/\rho_e$. Denote $d_j=\omega^2-k^2 v_j^2$, $u=m_iR$. The dimensionless external log derivative is
$$
 D_e=-wK_1(w)/K_0(w),\quad w=R\sqrt{-m_e^2}
$$
for a decaying exterior, and $D_e=-wH_1^{(1)}(w)/H_0^{(1)}(w)$ with $w=Rm_e$ on the outgoing continuation for radiation. Continuity of $P_1$ and $v_r$ requires
$$
 -u J_1(u)d_e/X-J_0(u)D_e d_i=0.
$$
The script solves the real and imaginary parts starting from the ideal fast frequency at $m_i=j_{0,1}/R$. It checks the branch via the radial argument and external phase-speed condition as well as the complex residual. The radiation loss is in this boundary condition. Adding a second leakage rate by hand would count it twice.

## Rates and the role of heating

For the nominal parameters, five density–temperature heating powers use the familiar heating examples of Kolotkov et al. converted from specific to volumetric heating by increasing the density exponent by one. Rates include both transport mechanisms. The nominal loss slope is $c=-0.5$.

| Heating | $(a,b)$ | $\mathrm{Im}\,\omega$ (s$^{-1}$) | Amplitude after 960 s relative to start |
|---|---|---:|---:|
| Constant per volume | $(0,0)$ | −0.004923 | 0.0089 |
| Constant per mass | $(1,0)$ | −0.004833 | 0.0097 |
| Ohmic example | $(1,1)$ | −0.004774 | 0.0102 |
| Mode conversion | $(7/6,7/6)$ | −0.004749 | 0.0105 |
| Anomalous conduction example | $(1/2,-1/2)$ | −0.004908 | 0.0090 |

The ideal frequency gives 15.3439 s. Conduction alone damps at 0.002355 s$^{-1}$ and viscosity alone at 0.002418 s$^{-1}$. Combined without thermal imbalance the damping is 0.004774 s$^{-1}$. The coupled solution gives 15.346 s to the precision of the table. Reducing $X$ to 42 at the original internal field still gives a trapped mode, 15.503 s with exponent $-0.004669$ s$^{-1}$. As a radiation test, $X=42$ and $v_i=2000$ km/s give an outgoing fast branch. Its ideal leakage exponent is $-0.001399$ s$^{-1}$ and the coupled exponent is $-0.004032$ s$^{-1}$ at period 4.38 s. That test is remote from a 25 s interpretation.

## Conditional 25-second experiment

At the original internal field, keeping the other inputs fixed but solving for $R$ under constant heating per mass gives $R=6.0195$ Mm at $X=60$ and $6.0469$ Mm at $X=100$. These deliberately exceed the quoted 3.5 Mm radius. This calculation quantifies the geometric change needed before asking about sustained 25 s oscillations. At $X=60$ the exponent is $-0.003031$ s$^{-1}$, leaving 5.45% amplitude after sixteen minutes. For each of the five laws, both contrasts, both loss slopes and integer multiples 1 through 6 of the lower-limit density at fixed Alfvén speeds, every rate remains negative. Even the least damping, 0.000354 s$^{-1}$, leaves only about 71% amplitude. As an explicit sensitivity criterion, less than 10% decline requires a damping rate below $-\log(0.9)/960\simeq 0.000110$ s$^{-1}$. The chosen detectability threshold is illustrative.

The marginal density exponent for $b=0,c=-0.5$ at the matched radius is 36.52, 5.54 and 2.63 at density multiples 1, 3 and 6. At larger density, radiative derivatives increase as $n$ and the transport rates decrease roughly as $1/n$. For the mode-conversion exponents a neutral fast branch occurs at 11.20 times the density floor with the nominal coefficients, 7.92 times for doubled loss normalization, or 6.13 times if both transport coefficients are reduced to 30%. These thresholds give periods near 24.99 s.

A neutral root alone is insufficient evidence for sustained coherent oscillations. In the conversion case $A<0$ and the heating temperature sensitivity can make $B>0$ at high density. The local constant-pressure thermal response then has positive growth $(B-A)/\gamma$, obtained by setting $y=0$ in the energy equation. A thermal stability check of the actual background would be essential. Thus a formal balance is available in the extended parameter space but the specified standard laws at the nominal geometry and observed density floor cannot account for the period and persistence together. Resolving a real event would require the effective waveguide radius and transverse structure, heating derivatives, transport and possible repeated excitation. The computed rates are linear modal amplitudes, without a claim of a unique conversion to line intensity.
