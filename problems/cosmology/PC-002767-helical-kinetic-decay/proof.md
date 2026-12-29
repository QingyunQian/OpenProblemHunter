# Kinetic decay of freely evolving helical fields in an ionized void

## Result and physical history

The fluid termination line $L_B/v_A\simeq t_{\rm available}$ is **not necessary** below the mean free path. I give a specified, freely evolving kinetic family for which both field observables can be followed past ten initial Alfvén times, and a second family with identical initial field, current, density and scalar temperature for which there is exactly no decay. The first exhibits a rapid loss, partial recovery and a finite-time residual. The distinction comes from particle phase space. Neither the initial Alfvén time nor magnetic helicity alone determines the result.

Take a uniform, ionized hydrogen patch in a deep void after reionization. Set $n_i=n_e=n=2\times10^{-9}\ {\rm cm}^{-3}$ and initial $T_i=T_e=T=10^4$ K. These are chosen inputs. Over the short intervals below neglect cosmological expansion and external heating. Density stays uniform and **particle temperatures are allowed to evolve**, with no thermostat. Use nonrelativistic collisionless Vlasov dynamics in the magnetic (Darwin) limit, with the physical proton mass. Compare two wavelengths at the same initial amplitude of vector potential.

With $\mathbf h=(\cos kz,\sin kz,0)$, set $\mathbf A=A(t)\mathbf h$, $\mathbf B=-kA\mathbf h$. The field has zero mean and maximum negative helicity, $\langle\mathbf A\cdot\mathbf B\rangle=-B_{\rm rms}^2/k$. A homogeneous isotropic ensemble can be made by randomizing the phase and spatial orientation of each realization. The energy-weighted inverse wavenumber $L_B=1/k$ remains exact by the symmetry proved below. The single shell avoids extrapolating a numerically fitted inverse-cascade exponent across many decades.

Define
$$
v_s=\sqrt{k_B T/m_s},\qquad d_s^2=\frac{m_s}{\mu_0 n e^2},\quad
K=kd_e,\quad t_0=(kv_e)^{-1},\quad a=\frac{eA}{m_e v_e},\quad a(0)=.35.
$$
Use $t_{\rm available}=800t_0$ and $v_A=B_{\rm rms}/\sqrt{\mu_0 n(m_p+m_e)}$. With an assumed Coulomb logarithm 30 the NRL electron collision rate $2.91\times10^{-6} n_{\rm cm^{-3}}\ln\Lambda\, T_{\rm eV}^{-3/2}\ {\rm s}^{-1}$ is $2.18\times10^{-13}\ {\rm s}^{-1}$. The corresponding initial mean free path is $1.78\times10^{18}$ m. Even the indicative phase-mixing collision parameter $\nu_e t_0 (t/t_0)^3$ (integrated diffusion on velocity scales shrinking as $1/kt$ up to constants) stays below .022. This is a check of the ordering, not a bound on every fine velocity structure. The solution is for the collisionless equation.

| $K$ | initial $B_{\rm rms}$ (T) | $L_B$ (m) | $L_B/d_i$ | $t_0$ (s) | initial $t_A/t_0$ |
|---:|---:|---:|---:|---:|---:|
| 1.6 | $1.0432\times10^{-14}$ | $7.427\times10^7$ | .01459 | 190.8 | 76.54 |
| 2.0 | $1.3039\times10^{-14}$ | $5.941\times10^7$ | .01167 | 152.6 | 61.23 |

## Nonlinear kinetic problem

For each species use the conserved transverse canonical momentum $\mathbf P=m_s\mathbf v_\perp+q_s A\mathbf h$, where transverse here means perpendicular to $z$. Let $p,\phi$ be polar coordinates of $\operatorname{sgn}(q_s)\mathbf P/(m_sv_s)$, $\theta=kz-\phi$, $u=v_z/v_s$, $r_s=v_s/v_e$. The Hamiltonian in units of $k_B T$ is
$$
 {\cal H}_s=\tfrac12[u^2+p^2+r_s^2a^2-2r_s a p\cos\theta].
$$
The Vlasov characteristics in $\tau=t/t_0$ are exactly
$$
p'=0,\quad \theta'=r_s u,\qquad u'=-r_s^2a p\sin\theta.
$$
A simultaneous rotation in the transverse plane and translation in $z$ preserves the dynamics. The reduced distribution is independent of $z$ at fixed $p,\theta,u$. If it is initially symmetric under $(\theta,u)\mapsto(-\theta,-u)$ that symmetry persists. Each species has spatially constant density, zero axial current and zero current perpendicular to $\mathbf h$ in the transverse plane. This verifies both charge neutrality and the assumed single spatial harmonic even at finite amplitude.

Ampère's law becomes
$$
 (1+K^2+r_i^2)a=\sum_s r_s\langle p\cos\theta\rangle_s.
$$
Here averages are over the conserved particle weights of each species. This follows by subtracting the mechanical shift $r_sa\mathbf h$ in the signed transverse momentum and using $k^2 A=\mu_0 J_h$. The electric field is $-\dot A\mathbf h$. No externally imposed field or damping rate is used. Differentiation verifies conservation of
$$
 \sum_s\langle{\cal H}_s\rangle_s+K^2 a^2/2
$$
because the coefficient of $a'$ vanishes by Ampère's law. In full Maxwell theory the left hand side of the field equation gains $(k\lambda_D)^2a''$, $\lambda_D=d_ev_e/c$. Here $k\lambda_D=.00208,.00260$ and the kinetic evolution of interest has frequencies of order $1/t_0$ or lower. The magnetic limit removes the fast transverse radiation branch and assumes no incoming radiation or imposed fast electric oscillation. It is not an approximation in field amplitude.

## Initial-value solution

Start with isotropic Maxwellians about the local bulk velocities, ions at rest, electrons at $-K^2 a(0)v_e\mathbf h$. This provides the full required current. In the signed transverse variables the Gaussian means along $\mathbf h$ are $m^{(0)}_e=(1+K^2)a(0)$ and $m^{(0)}_i=r_i a(0)$, with unit variance in every velocity direction. Thus the normalized measure per species is proportional to
$$
 p\,dp\,d\theta\,du\,
 \exp[-(p^2+(m_s^{(0)})^2-2p m_s^{(0)}\cos\theta+u^2)/2].
$$
The simulation transports this full distribution. The collisionless decay has an exact initial check. At $\tau=0$, $a'=0$ and
$$
\frac{a''}{a}=-\frac{K^2}{1+K^2+r_i^2}.
$$
Indeed $(\langle p\cos\theta\rangle_s)''=-r_s^2 m_s^{(0)}+r_s^3 a$, since $\langle p^2\sin^2\theta\rangle_s=1$. Loss of phase alignment by axial motion therefore acts immediately on the thermal transit time. Free streaming alone would leave only Gaussian suppression factors $\exp[-r_s^2\tau^2/2]$ in the two current moments. The actual force is a self-consistent pendulum force. It allows rephasing and trapping, which is why keeping it matters.

### Numerical observations

Use weighted characteristics, with no stochastic particle noise. Initialize $p$ by Gauss–Legendre quadrature on $[0,9]$, $\theta$ by midpoint quadrature on $[0,\pi]$ (the other half is supplied by the symmetry), and $u$ by the midpoint rule under $u=3\sinh(3s)$ for $|s|\le1/2$, including the Jacobian. The axial parameter $J$ in the output specifies $\max(52,\lceil 6.5 J r_s/\pi\rceil)$ points. A leapfrog step uses the field reconstructed from all the weighted particles. Energy at integer times uses synchronized velocities.

All magnetic amplitudes below are relative to the initial field. In the last columns take the time rms of the spatial rms over the specified intervals, since residual oscillations need not converge pointwise on fine velocity grids.

| $K$ | at $\tau=1$ | first minimum in $0<\tau\le5$ | $\tau$ at minimum | $200$–$800$ | $500$–$800$ |
|---:|---:|---:|---:|---:|---:|
| 1.6 | .738 | .383 | 3.0 | .579 | .580 |
| 2.0 | .722 | .415 | 2.7 | .616 | .616 |

These values use $\Delta\tau=.1$, 12 angular points, 18 radial points and $J=920$. The displayed minimum is located on the time grid. The attached output shows the separate quadratures and refinements. Including the coarsest run, late rms values change by less than .005 in each case. The sampled energy imbalance in units of initial magnetic energy drops from about .0095 to .0024 or less when halving the time step. This is convergence evidence for the observables, not a uniform error bound on the phase-mixed distribution.

At fixed length the fluid stopping prescription at $\tau=800$ gives amplitudes .096 and .077. Even in the **last** window the characteristic Alfvén times evaluated at the measured rms are only about 132 and 99 in units of $t_0$. The field has lost energy and settled into a fluctuating population well before the fluid estimate would put it near termination. There is no assertion of an infinite-time plateau. The kinetic time for the first drop is far shorter than $t_A$. The helicity changes with $A^2$ as permitted by the induced parallel electric field. Because $k$ is preserved, $L_B$ never approaches the Coulomb mean free path and no collisional handoff is required in these histories.

## An exact nondecaying comparison

Keep the same magnetic field, density, initial current, mean velocities and scalar temperatures. Leave the ions Maxwellian and use for the electrons
$$
 f_e=C\exp\left[-\frac{H_e-(1-\sigma^{-1})|\mathbf P|^2/(2m_e)}
 {k_B T_z}\right],\qquad
 \sigma=1+K^2,\quad T_z=\frac{3T}{1+2\sigma}.
$$
Here $H_e$ is physical energy and $T_z$ refers to the coordinate axis. For a time-independent field with zero electric field both $H_e$ and $\mathbf P$ are constants of motion. Completing the square gives a perpendicular temperature $\sigma T_z$ in each direction transverse to $z$ and bulk velocity $(\sigma-1)q_e A\mathbf h/m_e$. The density is uniform since $|\mathbf A|$ is constant. The current is $n e^2 K^2 A\mathbf h/m_e=k^2 A\mathbf h/\mu_0$. The trace temperature is $T$. Thus this is an exact equilibrium even with the Maxwell displacement current retained. The construction uses the classical one-dimensional canonical-momentum method. Its role here is to give a matched comparison. No stability to arbitrary three-dimensional perturbations is needed for, or inferred from, this existence statement.

This family is deliberately different from the nonhelical two-dimensional island ensembles studied by Cai et al. There are no independent Fourier shells to merge. The result answers the specified-initial-data problem and the necessity of the stopping rule. It cannot be extrapolated into a universal decay exponent for broadband intergalactic turbulence.
