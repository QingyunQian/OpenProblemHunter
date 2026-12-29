# A local-drift heating curve for dark photons in a clumpy IGM

## Scope and heat per crossing

This is a conditional calculation using Eqs. (14)–(16) of Li, Lin, Xing and Zhang. Adopt their one eV per baryon **mean** heat budget for $2\le z\le6$. We specify a Lagrangian density model, a cold comoving dark component and coherent driving domains. The result is an upper envelope for that model. It does not validate continued absorption after saturation or replace a flux-power likelihood for Lyman-$\alpha$ data.

Write $a=(1+z)^{-1}$, $u=\log a$, $H=H_0\sqrt{\Omega_m/a^3+1-\Omega_m}$ with $H_0=67.4$ km s$^{-1}$ Mpc$^{-1}$ and $\Omega_m=.315$ as numerical inputs. Put $\omega=m/\hbar$ for mass energy $m$ in eV. Assume fully ionized hydrogen with constant $T_e=1$ eV, $n_b=n_e=\bar n_{b,2}(3a)^{-3}\Delta$, and $W_*=n_eT_e/2$. Let dark photons trace the same overdensity with $\rho_D/n_b=5\times10^9$ eV. Normalize the plasma frequency to the paper's rounded homogeneous resonance $m_2=9\times10^{-14}$ eV at $z=2$. Then $\hbar\omega_p=m_2(3a)^{-3/2}\Delta^{1/2}$.

Define $\xi=-(2/3)d\log\omega_p/du$ **along a fluid trajectory**. Detuning grows linearly at a simple crossing, $|\dot\omega_p|=(3/2)H\omega|\xi|$. Keeping the same order-unity convention as Eq. (15) so homogeneous matter gives precisely its duration, use
$$
 t_r=(H\omega|\xi|)^{-1/2}.
$$
Consequently Eq. (14) in three dimensions gives
$$
 Q_r=\frac{1.22\,\epsilon^{10/7}\rho_D^{5/7}\omega W_*^{2/7}t_r}{n_b}
 =1.22\,\epsilon^{10/7}
 \left(\frac{\rho_D}{n_b}\right)^{5/7}
 \left(\frac{n_e T_e}{2n_b}\right)^{2/7}
 \sqrt{\frac{\omega}{H|\xi|}} .
$$
The factors of local density in the prefactor cancel here only because both dark matter and electrons track the local baryon density with fixed ratios and temperature. Density still sets the crossing, the local drift and the physical size. Using the mean baryon density as the denominator of each local injection would incorrectly multiply the result by $\Delta$.

## A joint density and drift distribution

Label equal-baryon-mass parcels by $y$ of standard normal density $\varphi$. Specify
$$
 \log\Delta=s(a)y+\tfrac12s(a)^2,\qquad s(a)=0.65(5a)^\alpha,\qquad \alpha=1/2 .
$$
The same $y$ is used at all epochs. Thus $\langle\Delta^{-1}\rangle_{\rm mass}=1$, the volume PDF has log-mean $-s^2/2$, and the volume-mean density is correct. The fixed label prescribes rank-preserving evolution. A one-time density PDF by itself could not determine local crossing rates. The peculiar contribution to the material log density change is $\alpha s(y+s)$ per unit $u$, consistent with a corresponding local velocity divergence. We use this prescribed kinematic drift, without assuming a nonlinear structure-formation solution.

For each mass, the resonant density, label and drift at $u$ are explicit:
$$
 \Delta_r=(m/m_2)^2(3a)^3,\quad
 y_r=\frac{\log\Delta_r}{s}-\frac s2,\qquad
 \xi_r=1-\frac{\alpha}{3}\left(\log\Delta_r+\frac{s^2}{2}\right),\qquad
 \frac{dy_r}{du}=\frac{3\xi_r}{s}.
$$
For $4\times10^{-14}$ through $6\times10^{-13}$ eV, $\xi_r>0$ throughout the interval. Its minimum is at the upper mass and $a=1/3$, above 0.30. Thus each participating label crosses once. A drift that admits multiple simple crossings would require each branch separately, and the local linear sweep must be reconsidered near a tangency.

## Which patches count

For the controlled example take the response to be local in internally homogeneous parcels of proper linear size $L=L_0(5a)\Delta^{-1/3}$ with $L_0=1$ AU. This is a fixed mass scale for the coherence test. It specifies the minimum region over which the uniform driver of the sustained model is required. Its internal plasma detuning across the region is assumed negligible compared with $1/t_r$, with boundary transport neglected, as in a local periodic calculation. The parcels can lie within larger smooth density structures. We treat the composition, drift and width as fixed over $t_r$, much shorter than the expansion time.

In the gas frame prescribe a cold field with characteristic wave number $\omega v_D/c^2$ and angular frequency spread $\omega(v_D/c)^2$, taking $v_D=1$ km/s. Use the one-radian convention and retain a crossing if
$$
 C=\mathbf1\{\omega v_D L/c^2\le1,\ \omega (v_D/c)^2 t_r\le1\}.
$$
The first inequality limits spatial phase variation, the second limits loss of temporal coherence during the crossing. No coherent addition between patches is made. Unknown heating outside this domain is assigned zero, giving a conservative coherent-contribution test if extra heat is nonnegative. A smaller required coherent region or a prescription for incoherent heating can change the bound. The assumed cold width and patch size are scenario inputs, not measured IGM parameters.

## Curve

For $\epsilon_0=2.6\times10^{-12}$ define
$$
 F(m)=\int_{\ln(1/7)}^{\ln(1/3)}
  \varphi(y_r)\frac{3|\xi_r|}{s}\,C\,Q_r(\epsilon_0)\,du,\qquad
 \epsilon_{\max}(m)=\epsilon_0
 \left[\frac{1\ {\rm eV}}{F(m)}\right]^{7/10}.
$$
This is the mass average obtained by changing variables from labels to crossing times. Parcels outside the epoch contribute zero, so do not renormalize by the crossing fraction. The rate factor and the residence time give a combined dependence $\sqrt{|\xi|}$ at fixed label density in this integral. The local factor $|\xi|^{-1/2}$ alone would give the wrong crossing measure. There is no finite constraint from this prescription where $F=0$.

| $m$ ($10^{-13}$ eV) | crossing mass fraction | $F$ (eV) | $\epsilon_{\max}$ ($10^{-12}$) | same limit for frozen $s=.65$ |
|---:|---:|---:|---:|---:|
|.6|.0829|.0641|17.79|21.73|
|.9|.3374|.3214|5.75|5.26|
|1.25|.6417|.7023|3.33|2.99|
|1.5|.7864|.9126|2.77|2.59|
|2|.9080|1.1246|2.39|2.41|
|2.5|.8595|1.1134|2.41|2.51|
|3.2|.6070|.8462|2.92|3.01|
|4|.2976|.4572|4.50|4.22|
|5|.0898|.1559|9.55|7.41|

At the reference width all crossing mass in this table passes both gates. For $v_D=2.5$ km/s with the same region, the sampled masses at and above $1.25\times10^{-13}$ eV have no accepted region. This sharp loss comes from the spatial cut since $L_r\propto m^{-2/3}$, independently of redshift. For $L_0=.2$ AU at that higher speed the spatial cut relaxes and temporal rejection alone weakens the limit at $5\times10^{-13}$ eV from 9.55 to 9.58 in the tabulated units. A finite heat upper limit outside the coherence domain cannot be inferred by extending the uniform drive law there.

The homogeneous calculation at $z=2$ gives $2.455\times10^{-12}$ with these explicit thermodynamic ratios, close to the paper's approximate $2.6\times10^{-12}$. To enforce the paper's exact normalization at that point, multiply all limits by $2.6/2.455$. The verifier checks crossing fractions against a Gaussian CDF, repeats integration with changed tolerance, and independently integrates over labels with numerical root solving at three masses. Numerical precision exceeds physical accuracy. The results remain contingent on the sustained, sideband-dominated 3D law applying throughout each retained crossing, on the stated heat weighting, on smooth local detuning and on the specified coherence prescription.
