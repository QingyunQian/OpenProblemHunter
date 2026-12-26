# What circulates with polarization memory?

I use the lossless, steady-velocity and microscopic momentum approximation of [Silveirinha, Secs. II–IV, in particular (16) and (31)](https://arxiv.org/pdf/1702.05919). There are two different energy currents to keep track of. In that approximation **one must in general add a dispersive current** to $`E\times H`$. The current need not have zero vector integral on closed orbits. I also give the balance before the microscopic approximation, because a small bulk velocity by itself does not justify every material momentum subtraction.

## 1. A lossless memory realization

Write $`D_t=\partial_t+v\cdot\nabla`$ for transport in a stationary flow. Take number density $`n`$ satisfying $`\nabla\cdot(nv)=0`$ and no outward transport from the body. Use real mass-normalized oscillators $`X_j`$ per material element, with stationary strengths $`A_j`$ and frequencies $`\nu_j>0`$:

```math
D_t^2 X_j+\nu_j^2 X_j=A_j^T E',\qquad
 P=n\sum_j A_j X_j,\qquad E'=E+v\times B .
```

For instance a single axial oscillator transported around a ring has the sine memory kernel $`\sin(\nu s)/\nu`$ applied to the past comoving drive **along the orbit**. In a retarded solution one must specify the initial oscillations or the lossless turn-on prescription. This is the ordinary Lorentz electric dielectric with the first-order motional electric coupling. In SI units

```math
D=\epsilon_0 E+P,\qquad H=B/\mu_0+v\times P .
```

The sign follows also from the interaction $`P\cdot(E+v\times B)`$, whose magnetic derivative is $`P\times v`$. Terms requiring second-order Lorentz corrections are outside this model. Stationary inhomogeneous coefficients are allowed in the equations as written. In the standard homogeneous comoving oscillator model the coefficients are constant along a trajectory.

With no free sources in the volume, Maxwell's equations imply

```math
-\nabla\cdot(E\times H)=
 \partial_t\left(\frac{\epsilon_0 E^2+B^2/\mu_0}{2}-P\cdot(v\times B)\right)
 +E'\cdot\partial_t P .
```

Here $`(v\times P)\cdot\partial_t B=-P\cdot(v\times\partial_t B)`$. Now put $`Y_j=D_t X_j`$. Multiplying the material equation by **the laboratory derivative** $`n\partial_t X_j`$ gives

```math
\begin{aligned}
 \partial_t W+\nabla\cdot S&=0,\\
 W&=\frac{\epsilon_0 E^2+B^2/\mu_0}{2}-P\cdot(v\times B)
 +n\sum_j\left[
 \partial_t X_j\cdot Y_j-\tfrac12(|Y_j|^2-\nu_j^2|X_j|^2)\right],\\
 S&=E\times H+v J,\qquad
 J=n\sum_j\partial_t X_j\cdot Y_j .
\end{aligned}
\tag{1}
```

Indeed the material derivative on $`Y_j`$ integrates by parts in space with weight $`n`$, and $`D_t\partial_t X_j=\partial_t Y_j`$. No choice of a global comoving inertial frame was made. The extra current is tangent to the boundary. $`W`$ is a conserved wave energy for prescribed stationary motion. Its positivity is not needed and cannot in general be assumed. The balances are exact for the displayed equations before any slow-velocity expansion. At an interface use no normal transport and ordinary Maxwell transmission.

The construction has a useful generalization. If the internal realization per element has stationary Lagrangian $`L_0(X,Y,x)`$ with $`Y=D_t X`$, and couples linearly via $`E'\cdot P`$, $`P=nP_0(X,x)`$, replace the material part of $`W`$ by $`n(\partial_t X\cdot L_{0,Y}-L_0)`$ and $`J`$ by $`n\partial_t X\cdot L_{0,Y}`$. This follows by the same product rule from $`D_t L_{0,Y}-L_{0,X}=P_{0,X}^T E'`$. It covers continuous lossless oscillator superpositions when the energy and derivative integrals converge. Additional spatial couplings or baths require their own currents.

## 2. Which momentum is obtained?

Take a fixed integration volume bounded in vacuum, containing the entire body. In the setting of the source the exterior macroscopic and microscopic fields agree, the microscopic total energy obeys source-free conservation, and material does not cross the boundary. Write $`\tilde w`$ for microscopic energy including rest, $`\rho,j_m`$ for rest-mass density and current, and $`S_m`$ for microscopic matter energy flux including rest. With microscopic fields $`e,b`$, the total current is $`e\times b/\mu_0+S_m`$. Subtract (1) and the mass continuity equation multiplied by $`c^2`$. Integration against position, with zero difference in normal flux, gives exactly

```math
c^2 p_{\rm field}
 =\int S\,dV+\partial_t\int x(\tilde w-\rho c^2-W)\,dV
 -\int(S_m-c^2j_m)\,dV,\qquad
 p_{\rm field}=\int\epsilon_0 e\times b\,dV .
 \tag{2}
```

Periodicity of the non-rest first moment removes its derivative on average. Boundedness suffices for a long-time Cesàro average. At the accuracy of the microscopic matter-current replacement used to obtain (16) of the source, $`S_m/c^2`$ is replaced by $`j_m`$. The extension of (31) at that same accuracy is therefore

```math
\langle p_{\rm field}\rangle
 =c^{-2}\int\left(\langle E\times H\rangle+
 v\langle J\rangle\right)dV .
 \tag{3}
```

It is the flux in (1), rather than wave energy times a guessed transport velocity, that enters this result. Adding an internally supported solenoidal flux cannot change (3), by integration against position.

For specificity consider the regular small-speed limit of a time-harmonic state off material poles, with peak phasors proportional to $`e^{-i\omega t}`$. For a stationary scalar dielectric at zero speed write $`\epsilon(\omega)=\epsilon_0+n\sum_j A_j^2/(\nu_j^2-\omega^2)`$ (absolute permittivity). Since $`J`$ is already multiplied by $`v`$, to first order

```math
v\langle J\rangle
 =v\frac{n\omega^2}{2}\sum_j
 \frac{|A_j^T E^{(0)}|^2}{(\nu_j^2-\omega^2)^2}
 =v\,\frac{\omega}{4}\,(E^{(0)})^\dagger
 \partial_\omega\epsilon(\omega)\,E^{(0)} .
 \tag{4}
```

Use the tensor permittivity for a tensor response. The Abraham term in (3) must still be evaluated with **moving-medium** fields. In an instantaneous limit at fixed static susceptibility (4) tends to zero. At finite speed on a uniform orbit each angular Fourier component instead has comoving frequency $`\omega-m\Omega`$ and one uses the products of lab and comoving derivatives in (1), including interference between components. A small $`|v|/c`$ need not make $`|m\Omega|/\omega`$ small.

## 3. A nonvanishing vector correction

In a thin circular ring of radius $`R`$ rotating at angular speed $`\Omega`$ take a single axial oscillator with coupling $`A`$. Illuminate using a vacuum axial electric phasor independent of height,

```math
E_z=J_0(kr)+b_1 J_1(kr)\cos\theta,\qquad k=\omega/c .
```

These are regular source-free cylindrical waves, and the magnetic field follows from Faraday's law. Use real $`b_1`$ and let $`a_0=J_0(kR)`$, $`a_1=b_1 J_1(kR)`$ be nonzero. The ring average of $`e_\theta |E_z|^2`$ is $`a_0 a_1\hat y`$. Hence the first-order extra term in $`c^2\langle p_{\rm field}\rangle`$ per material element, to leading order in dilution and relative cross-section size, is

```math
\Omega R\,\frac{\omega^2 A^2 a_0a_1}{2(\nu^2-\omega^2)^2}\,\hat y .
```

This has zero net mass translation and a nonzero wave correction. A single azimuthal harmonic with uniform intensity would miss the effect.

To justify the dilute test take first a finite smooth axisymmetric toroidal body with small density scale and the indicated axial response. At zero flow the volume integral equation on a bounded region has a convergent small-contrast Neumann expansion. The vacuum electric kernel is bounded in $`L^2`$ there since its second-derivative Coulomb part is a bounded Fourier multiplier and the remaining local kernels are integrable. Thus the zeroth-speed field tends in $`L^2`$ to the incident field and its intensity in $`L^1`$. The coefficient linear in density and speed is the stated incident-field integral. For this axisymmetric geometry the three excited azimuthal sectors stay separate and away from poles for small rotation, so the regular expansion entails no unbounded sequence of Doppler shifts. Shrinking the cross section in that coefficient gives the thin-ring result, nonzero also for sufficiently thin finite rings.

The [check](check.py) retains the three Doppler denominators and the comoving drive factor $`1-m\Omega/\omega`$ from $`B_r=mE_z/(\omega r)`$. It verifies the pointwise balance and the integrated first-order coefficient. It tests the dilute forced solution and does not assume generic dynamical stability.

## 4. Precision of the conclusion

If only the **bulk** speed is declared small, one must retain the last term of (2) unless the microscopic approximation is also made. Zero net mass current is not a proof of zero non-rest matter current. For example, even the kinetic energy transported by a carrier with velocity $`v+w`$ and zero-mean internal velocity $`w`$ has terms $`\langle |w|^2\rangle v/2+\langle ww^T\rangle v`$ per unit mass at first order in $`v`$. Material stresses and binding energies can also matter. Equation (2) states exactly what must be subtracted in a more precise microscopic model. A constitutive memory kernel alone does not specify that subtraction. Likewise absorption, external work maintaining circulation, or a growing instability can invalidate the source-free periodic argument. If there are power densities, their difference contributes a first spatial moment to (2). Thus (3) answers the question at the accuracy of the nondispersive calculation, without identifying a conserved macroscopic wave flux with exact microscopic field momentum beyond that accuracy.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
