# A magnetic image from two coupled surface ports with quadrature coupling

The topology argument concerns the auxiliary band model. The two-port response survives removal of the cone. Changing m reverses an ordinary gyrator as well. The small cover admittance is an independent assumption.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9356#issuecomment-8107993465) finds an unchanged sign under velocity reversal and about 6.95% largest error without dispersion and momentum-dependent mass versus 6.75% with them. At Z₀Y_b = 0.01 and 0.1 the errors increase to about 18% and 75%.

**Yes, with an engineered port to the surface modes.** Use an alternating stack of gyromagnetic Chern layers, dimerize the first few rows of interlayer couplings at its side face, and couple the two edge channels of each repeat to crossed electric ports. Illuminate with a short charged wire and phase-resolve the magnetic field in vacuum. The part odd in the dimerization has, in a specified near-field limit, the vector field of a magnetic charge at the mirror point of each end of the wire.

This is a narrow-band construction. Its essential difference from the [electronic effect](https://arxiv.org/abs/0811.1303) is that the antisymmetric admittance comes from the *driven resolvent* of the gapped surface. There is no filled electronic sea, no quantized dc Hall conductance and no implication that opening the gap on a bare sample suffices.

## 1. Coupled layers and a port that sees the cone

Take vacuum at $`z>0`$, the crystal at $`z<0`$, and **stack along $`y`$**. The side face initially cuts a single chiral edge of each layer. Work near a common frequency $`\omega_D`$ in a bulk gap, with velocities $`+v,-v`$ along $`x`$ on the alternating layers $`A,B`$. The repeat spacing is $`a`$. The relevant starting point is a single cone at the stack zone boundary, as in the [photonic antiferromagnet of Chen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12124350/). I use a weakly coupled resonator implementation with adjustable dimensions, not that experiment's lattice constants.

Here is a specific coupled-mode prescription. Frequencies are measured from $`\omega_D`$. Choose the nearest interlayer elements from $`B_n`$ and $`B_{n-1}`$ into $`A_n`$ to be $`-i t_1`$ and $`-i t_2`$ with their conjugates in reverse. The couplings can equivalently be real in a rephased layer basis with a relative quadrature at the ports. It is the phase **relative to the electric ports** that matters. Use opposite microwave hopping phases on successive directed links, obtainable by coupling to rotating modes at taps a quarter turn apart. For a rotating mode with angular factor $`e^{i\varphi}`$ the ratio of the two tap amplitudes is $`i`$ and complex conjugation reverses it. See [Owens et al.](https://arxiv.org/abs/1708.01651) for microwave hopping with broken time-reversal symmetry.

In the undimerized stack $`t_1=t_2=t>0`$ the half translation combined with conjugation interchanges the channels and preserves these matrix elements. The dispersion has only one crossing in the surface window, at $`k_x=0,k_y=\pi/a`$. Dimerize the couplings over the edge penetration depth, keeping the interior fixed. Write $`t_{1,2}=t\pm m/2`$, $`0<|m|\ll`$ the separation to other bands. Use edge coordinates at $`y=na,na+a/2`$ and remove the factor $`(-1)^n`$ from both amplitudes. For envelope plane waves $`e^{i(q_x x+q_y y)}`$ the upper right entry is

```math
-i(t_1e^{i q_y a/2}-t_2 e^{-i q_y a/2}).
```

Thus the surface operator is

```math
D_m=v q_x\sigma_z+2t\sin(q_y a/2)\sigma_x+
       m\cos(q_y a/2)\sigma_y .
```

At small momentum the gap is $`2|m|`$. Reversing $`m`$ exchanges distinct surface masses. As a topology check, for a smooth mass going from negative to positive along $`y`$, the continuum equation at $`q_x=0`$ gives $`\partial_y u=(m/ta)\sigma_z u`$. The normalizable solution has $`\sigma_z=-1`$ and disperses as $`-v q_x`$, one chiral channel. This offers an independent sign calibration.

At each repeat couple $`A`$ to a short $`x`$-oriented electric port and $`B`$ to a $`y`$-oriented one. Alternate the wiring sign of **both** every repeat. The sign is a real transformer reversal used on both input and output. This converts the zone-boundary momentum to the slowly varying vacuum field. An unpatterned probe a height $`h\gg a`$ away could have exponentially small overlap with the cone. The translated coupling is essential. Keep the port phases fixed as $`m`$ is reversed.

Use a high-impedance cover with these ports as a shunt load. This lets the tangential electric field drive both components and prevents a low-impedance metal face from shorting them. A circuit specification for the empty cover is identical parallel $`LC`$ branches in the two tangential directions tuned to $`\omega_D`$, with conductance $`Y_b`$ in parallel. The ideal admittance at resonance is zero for $`Y_b=0`$. [Sievenpiper](https://my.ece.utah.edu/~dschurig/7/ECE_5350_and_6350_Fall_2014/Assignment_5_files/seivenpiper.pdf) describes the high-impedance surface principle. The design requires the **evanescent** admittance on the relevant band of momenta to be small. A normal-incidence reflection phase alone does not verify this.

Use $`e^{-i\omega t}`$ and energy-normalized mode amplitudes per area. Up to a common port normalization, the envelope circuit and its resonant admittance at $`\omega=\omega_D`$ are

```math
\dot u=-(\Gamma I+iD_m)u+\sqrt{\gamma}\, E_\parallel,\qquad
K_D=\sqrt{\gamma}\,u,\qquad
G_m=\gamma(\Gamma I+iD_m)^{-1}.
```

Here $`\Gamma>0`$ is internal linewidth in angular frequency units and $`\gamma`$ has units of admittance times angular frequency. Vacuum reaction is included separately below. The two equal couplings implement power balance since $`\partial_t\|u\|^2/2=\operatorname{Re}(E_\parallel^\dagger K_D)-\Gamma\|u\|^2`$ after integration. This gives a passive realization with no Hall sheet inserted by hand. In particular

```math
G_m(0)=\frac{\gamma}{\Gamma^2+m^2}
 \begin{pmatrix}\Gamma&-m\\m&\Gamma\end{pmatrix},
\qquad \sigma_H=\frac{\gamma m}{\Gamma^2+m^2}.
```

The zero-momentum conversion vanishes without the mass and reverses with it. Cutting the coupling to either component also removes this conversion.

### An explicit bulk behind the surface

For specificity one can implement the following two-mode Chern layers in the lossless coupled-resonator limit. Denote orbital Pauli matrices by $`\tau`$, separate from the layer matrices $`\sigma`$. Take in-plane spacing $`a/5`$, $`u=k_x a/5`$, $`w=k_z^{\rm crystal}a/5`$ and

```math
H_\pm=b[\pm\sin u\,\tau_x+\sin w\,\tau_y+
                  (\cos u+\cos w-1)\tau_z].
```

Here $`b>0`$ is a frequency and a common positive carrier $`\omega_D`$ larger than all tight-binding shifts is understood. This is the two-band Chern model with opposite imaginary hoppings in the two layers. Reverse the gyromagnetic bias on alternate layers. Indeed $`H_-(u,w)=H_+^*(-u,-w)`$. The positive pole of the normalized coefficient vector has just one preimage $`(0,0)`$ with opposite orientations in the two layers, giving opposite unit Chern numbers. The squared norm divided by $`b^2`$ is $`1+2(1-\cos u)(1-\cos w)`$. Extend the undimerized interlayer hops as the identity in orbital space. The bulk gap about zero thus has half-width at least $`b-2t>0`$.

On depth planes $`j\le0`$ the hopping into plane $`j`$ from $`j+1`$ is $`b(\tau_z-i\tau_y)/2=b|+\rangle\langle-|`$ in the $`\tau_x`$ eigenbasis. The edge solution in each uncoupled layer is proportional to $`(1-\cos u)^{-j}|+\rangle`$ with frequency $`\pm b\sin u`$ for $`|u|<\pi/2`$. The missing forward hop annihilates it and the backward hop cancels the onsite $`\tau_z`$ term. The undimerized coupling preserves this subspace exactly, yielding one cone with $`v=ba/5`$. To see there are no additional midgap crossings, square the single-layer half-space operator. Apart from the scalar $`b^2\sin^2 u`$, it consists of the two products of a scalar one-sided shift minus $`1-\cos u`$ with its adjoint, in opposite orders. One product has the bulk continuum of the constant tridiagonal half-line chain, the other the same positive spectrum with the possible edge zero just found. On this complementary space the lower bound $`b-2t`$ still applies after stacking.

Now change $`t_1,t_2`$ on the exposed plane only and attach the ports to its $`|+\rangle`$ amplitudes. This is a local boundary perturbation. At $`u=0`$ it acts exactly as the mass above. Its projected strength away from zero is reduced by the surface probability $`1-(1-\cos u)^2`$ and its mixing to other bands tends to zero with $`u`$. The calculation below retains both orbitals, including this mixing. In a realization the electric ports and cover must be sufficiently weak and symmetric that the measured gap is controlled by the dimerization.

## 2. Source and Maxwell reaction

Use a thin wire normal to the face with charges $`+Q,-Q`$ at heights $`h,Lh`$ on the axis and current $`i\omega Q`$ in the $`+z`$ direction between them. This compact harmonic source satisfies continuity. The return end can be kept several source heights away. Use the convention $`F(\boldsymbol\rho)=\int d^2q\,e^{i\mathbf q\cdot\boldsymbol\rho}F(\mathbf q)/(2\pi)^2`$, $`q=|\mathbf q|`$. Set

```math
k_0=\omega/c,\quad k_z=\sqrt{k_0^2-q^2},\quad
\mathbf l=\mathbf q/q,\quad\mathbf s=\hat z\times\mathbf l,
```

with nonnegative real and imaginary parts of $`k_z`$. Resolve tangential vectors into $`(\mathbf l,\mathbf s)`$. The incident wave is TM. Twice its tangential electric field at the face is

```math
E^0=E_0\mathbf l,\qquad E_0=\frac{Qq}{\epsilon_0 k_z}
    (e^{ik_z h}-e^{ik_z Lh}).
```

Indeed the outgoing scalar Green function in this representation is $`ie^{ik_z|z-z'|}/(2k_z)`$ and the source vector potential is purely normal.

Define the total load current by $`\hat z\times H=K=K_D+Y_bE_\parallel`$. The outgoing TM and TE waves have tangential impedances

```math
Z_l=k_z/(\omega\epsilon_0),\qquad Z_s=\omega\mu_0/k_z .
```

Their $`\hat z\times H`$ equals $`-Z^{-1}E_\parallel^{\rm out}`$, with opposite sign for incidence. Therefore

```math
E_\parallel=E^0-ZK,\qquad
K_D=(G_m^{-1}+ZR)^{-1}R E^0,\qquad
K=Y_b R E^0+R K_D,\quad R=(I+Y_b Z)^{-1}.
```

This includes radiation and both polarizations of evanescent self-interaction.

Rotate $`D_m`$ into the $`(\mathbf l,\mathbf s)`$ basis by a real proper rotation. Write its entries as $`A,-A`$ on the diagonal and $`B-i m_q,B+i m_q`$ off diagonal, with $`m_q=m\cos(q_y a/2)`$. Both $`A,B`$ are unchanged on swapping $`t_1,t_2`$. Define the odd part of any observable to be half its difference for $`m`$ and $`-m`$. Inverting the two by two system gives **exactly within this model**

```math
\begin{aligned}
K_l^{\rm odd}&=0,\\
K_s^{\rm odd}&=\frac{\gamma R_l R_s m_q E_0}{\mathcal D},\\
\mathcal D&=(\Gamma+\gamma Z_lR_l+iA)
             (\Gamma+\gamma Z_sR_s-iA)+B^2+m_q^2 .
\end{aligned}
```

Thus the incident field, ordinary reflection and even TM loading cancel. The phase-sensitive exterior observable is

```math
H^{\rm odd}(\mathbf q,z)=
 K_s^{\rm odd}\left(\mathbf l-\frac{q}{k_z}\hat z\right)e^{ik_z z}.
\tag{1}
```

This follows directly from $`\mathbf k\cdot H=0`$ for the outgoing TE wave. Measure all three components with a small oriented loop and a phase reference to the source. If measuring $`B`$ in vacuum multiply the prediction by $`\mu_0`$.

## 3. Image law and its control parameters

Set $`Z_0=\sqrt{\mu_0/\epsilon_0}`$, $`\alpha=k_0 h`$, $`\lambda=Z_0|\sigma_H|`$. Take a family with fixed $`L>1`$, $`\Gamma/|m|>0`$ fixed, $`t/|m|`$ fixed and

```math
\alpha\ll1,\qquad
\lambda\ll\alpha,\qquad
Z_0 Y_b\ll\alpha,\qquad
a/h,\ v/(|m|h),\ ta/(|m|h)\ll1 .
```

The backing loss is real nonnegative here. On the main spectrum $`qh=O(1)`$, $`Z_l/Z_0`$ is of order $`1/\alpha`$, which explains the particularly strong weak-loading condition. The hierarchy requires deeply subwavelength, slow resonator channels. The footprint and distances to the other faces must be large relative to the sampled region. Work sufficiently far inside the isolated-cone frequency window for nonresonant, mass-dependent background terms to be negligible.

For fixed $`qh>0`$ in this limit, $`k_z\to iq`$ in scaled units and $`K_s^{\rm odd}/(\sigma_H E_0)\to1`$. Hence (1) is asymptotic in real space to the transform of

```math
\frac{Q\sigma_H}{\epsilon_0}
  (\hat z-i\mathbf l)\left[e^{-q(z+h)}-e^{-q(z+Lh)}\right].
```

The transform of $`e^{-qd}/(2q)`$ is $`1/(4\pi\sqrt{\rho^2+d^2})`$. Taking its negative gradient gives

```math
\boxed{\displaystyle
H^{\rm odd}(\boldsymbol\rho,z)=
\frac{g_{\rm im}}{4\pi}
\left[\frac{\mathbf R_1}{|\mathbf R_1|^3}
      -\frac{\mathbf R_L}{|\mathbf R_L|^3}\right]
+o\left(\frac{|g_{\rm im}|}{h^2}\right),\qquad
g_{\rm im}=\frac{2Q\sigma_H}{\epsilon_0},\quad
\mathbf R_b=(\boldsymbol\rho,z+b h) .}
\tag{2}
```

In a scan close to the lower end the second term is a small, known return correction. There is no magnetic charge in vacuum. The image lies on the other side of the boundary, and the far field of the neutral source need not have the single-image law.

For control of the inverse transform, $`|R_j|\le1`$ and $`\operatorname{Re}(Z_jR_j)\ge0`$. The real part of $`G_m^{-1}`$ is $`\Gamma I/\gamma`$ in the Hermitian sense. Thus $`|K_s^{\rm odd}|\le(\gamma/\Gamma)|E_0|`$ uniformly and $`\gamma/(\Gamma|\sigma_H|)`$ is fixed. For $`p=qh\ge2\alpha`$ the normalized integrand including measure is bounded by a constant times $`p e^{-\sqrt3 p/2}`$. For $`p<2\alpha`$ the two-end difference bounds $`|\epsilon_0 E_0/Q|`$ by $`(L-1)p`$, so the integral is bounded by a constant times

```math
\int_0^{2\alpha}p^2(1+p/\sqrt{|\alpha^2-p^2|})\,dp=O(\alpha^3).
```

This handles the light line as well as propagating waves. Dominated convergence proves the scaled absolute error in (2). The same argument permits a continuation of the coupled-mode theory at large momentum with a uniform normalized response bound. Such momenta are exponentially filtered. It is the long-wave part of the port and surface spectrum that must be matched.

### Discrete sampling by the ports

A possible concern is the reactive field of diffraction orders even when none of them is observed. Here is a sufficient port design for the limit, for the ideal cover $`Y_b=0`$. Use overlapping triangular weights in each direction to distribute a port current and the adjoint weights to sample voltage, normalized so the weights sum to unity for a constant envelope. These can be specified as distributed transformer taps. With periods $`(d_x,d_y)=(a/5,a)`$ the form factor is

```math
F(\mathbf k)=\prod_{j=x,y}\operatorname{sinc}^2(k_j d_j/2),
\qquad \operatorname{sinc}x=\sin(x)/x.
```

For an envelope momentum in the centered Brillouin zone, current in order $`\mathbf k=\mathbf q+\mathbf G`$ is $`T_{\mathbf G}K_D`$, with $`T_{\mathbf G}=F(\mathbf k)\operatorname{diag}(1,e^{-iG_y a/2})`$ in Cartesian coordinates. This follows by summing the translated ports, with the $`B`$ ports displaced by $`a/2`$. In the circuit equation replace $`Z`$ by $`\sum_{\mathbf G} T_{\mathbf G}^\dagger Z(\mathbf k) T_{\mathbf G}`$, and the incident drive by $`\sum_{\mathbf G} T_{\mathbf G}^\dagger E^0(\mathbf k)`$. Here impedance tensors are in common Cartesian axes. The real part of the load remains nonnegative.

For fixed $`p=qh`$, $`F(\mathbf q)\to1`$. For any nonzero reciprocal index $`n_j`$, its factor in $`F`$ is $`O((q_jd_j)^2/n_j^2)`$, by the sine zeros. Since the high-order impedance grows at most linearly in $`|\mathbf k|/k_0`$, the added load from all nonzero orders in units of $`1/|\sigma_H|`$ is

```math
O\left(\frac{\lambda}{k_0 a}(qa)^4\right)=o(1).
```

The source and the field readout at fixed positive $`z/h`$ have exponential suppression at the other orders. In the centered zone $`|\mathbf q+\mathbf G|\ge q`$ and the absolute form factors have a uniformly bounded sum. Thus the exponential large-$`p`$ bound continues to hold. At the light line a bounded extra input still gives a vanishing $`O(\alpha^2)`$ integral. These estimates also apply with the bulk model above since a damped Hermitian circuit restricted to ports has norm of the driven response at most $`\gamma/\Gamma`$ even after adding the passive load. This follows by taking the real part of the full mode equation against the solution. The port design controls the limit without asserting a zero cell-scale reactance for arbitrary point antennas.

## 4. Direct field check

[check.py](check.py) solves the two signs separately, inverts the loaded Maxwell system and integrates all three components in (1). No image amplitude is fitted. It uses the homogenized ports, not the higher diffraction orders in the preceding estimate. Take

```math
L=8,\quad k_0 h=.08,\quad a/h=.025,\quad
t/|m|=3,\quad b/|m|=15,\quad
\Gamma/|m|=.08,\quad \lambda=.001,\quad Y_b=0 .
```

This gives $`v/(|m|h)=.075`$. All are design parameters. For example $`|m|/\omega_D=.005`$ keeps the layer model well inside a positive-frequency band. The surface gap is then one percent of the carrier frequency. The values require small resonant cells and low loss.

Coordinates below are in units of $`h`$. The magnetic field unit is $`g_{\rm im}/(4\pi h^2)`$ for positive mass. The error uses the complex vector norm divided by the norm of (2), including the return image.

| Position | Image pair | Real part of resolved field | Relative error |
|---|---|---|---:|
| $`(0,0,.25)`$ | $`(0,0,.62531)`$ | $`(.00001,0,.62423)`$ | .00327 |
| $`(.75,0,.25)`$ | $`(.24080,0,.38901)`$ | $`(.23723,0,.39758)`$ | .02047 |
| $`(0,.75,.25)`$ | $`(0,.24080,.38901)`$ | $`(0,.23725,.39754)`$ | .02069 |
| $`(.8,-.9,.5)`$ | $`(.11114,-.12503,.19733)`$ | $`(.11116,-.12507,.20649)`$ | .03632 |
| $`(2,0,1)`$ | $`(.08584,0,.07690)`$ | $`(.08719,0,.08419)`$ | .06724 |
| $`(1,1,1.5)`$ | $`(.04107,.04107,.09478)`$ | $`(.04165,.04165,.10190)`$ | .06753 |

The surface code also compares the odd current to the exact matrix expression. For each azimuth it integrates separately in $`k_z h`$ on the propagating branch and $`|k_z| h`$ on the evanescent branch. Increasing the two Gauss–Legendre counts from 100 to 164, the azimuth count from 200 to 328 and the evanescent limit from 36 to 48 changes each field component by less than $`2\times10^{-7}`$. Scaling $`\alpha,a/h`$ by a common factor $`s`$ and $`\lambda`$ by $`s^2`$, the maximum relative errors at $`s=1,1/2,1/4,1/8`$ are .06753, .01704, .00428 and .00108 or smaller. The effect is sensitive to backing quality. At the original scale with $`Z_0Y_b=.01`$ the largest error grows to .183, and at .1 it grows to .753.

As a separate check, retain the explicit bulk orbitals. At each momentum write $`P_\pm=\Gamma I+i[\pm b\sin u\,\sigma_z+2t\sin(q_ya/2)\sigma_x]`$ and $`C=b(\cos u-1)`$. Eliminate one depth plane at a time by updating the projected resolvent

```math
F\gets[P_++C^2(P_-+b^2 F)^{-1}]^{-1}
```

from $`F=P_+^{-1}`$ on the innermost unpaired orbital. On the exposed plane add $`i m_q\sigma_y`$ to each $`P_\pm`$. Use $`\gamma F`$ as the admittance. Going from six interior updates to twelve while refining quadrature changes the normalized field by less than $`8\times10^{-8}`$ per component. The result differs from the surface table before rounding by less than $`5\times10^{-7}`$ per component. These refinement differences are numerical checks, not rigorous error bars.

An experimental test should compare complex fields for both dimerizations, verify the port and cover admittances independently, and move the source. The lower image must move to depth $`h`$ with the prescribed amplitude and sign, including the transverse component and the return contribution. The signal is proportional to the port coupling and eventually falls below a fixed noise floor in the weak-loading limit. Ordinary nonreciprocal circuits can mimic this exterior field. The independent single-cone and mass-wall tests identify its origin here. The result predicts a realizable response at the level of a passive resonator and Maxwell boundary model. It is not evidence of a measured effect in a particular crystal.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
