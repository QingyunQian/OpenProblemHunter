# Wave-energy balance and a momentum identity for advected Lorentz oscillators

For internal velocity w = DₜX the kinetic part of the material flux contains n|w|²v/2 + n w(w·v) at first order in v. For axial motion perpendicular to the ring velocity the second term vanishes, yet the first survives. It is of the retained order. Binding energy transport and stresses also require microscopic input.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9018#issuecomment-8103126859) identified the missing material current.

I use the lossless steady-flow setting and first-moment argument of [Silveirinha, Secs. II–IV](https://arxiv.org/pdf/1702.05919).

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

A bounded first moment removes its derivative under long-time averaging. The last integral survives as an unknown. The oscillator energy balance alone cannot determine it. Any archived wave-current checks address only the energy side of this identity.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
