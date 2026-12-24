# Hybrid strain coupling and the dilaton spectrum in two helical phase models

A scale-invariant effective construction with shared dipole symmetry at the hybrid point. A second model keeps the two individual helical strain energies fixed and switches their cross term independently.

For the director model the hybrid point raises the dilaton gap by a factor of the square root of two, changes transverse stiffness, and removes ordinary stiffness for the common phase. The small longitudinal dilaton weight is unchanged to leading order.

## Action

Use $`\Psi_a=r_a e^{i\theta_a}`$, $`a=1,2`$, a real compensator $`\phi>0`$, and $`\theta_\pm=(\theta_1\pm\theta_2)/\sqrt2`$. Choose positive dimensionless $`c,d,g`$ and nonnegative $`\eta`$. Take

```math
2{\cal L}=\dot\phi^2-c^2|\nabla\phi|^2+
\sum_a[\dot r_a^2-|\nabla r_a|^2+
r_a^2\dot\theta_a^2-d\phi^{-2}\sum_{ij}(\partial_i\partial_j\theta_a)^2]
-\eta\phi^{-2}(|\nabla\theta_-|^2-g\phi^4)^2.
```

The phase convention permits global shifts of each phase. Adding the same linear function of space to both is also exact. Indeed only the relative combination has first spatial derivatives. With vanishing surface terms the conserved common dipole is $`\int x_i\sum_a r_a^2\dot\theta_a\,d^2x`$, by integration by parts in the phase equations. With derivative weight one, radial fields of weight $`1/2`$ and phases of weight zero, each term has weight three.

## Vacuum and spectrum

Set $`\phi=r_a=v>0`$, $`\theta_-=Kx`$, $`K=\sqrt g\,v^2`$, $`\theta_+=0`$. Every potential square vanishes. Pure longitudinal translations change the two charged backgrounds with opposite phases and a combined translation and phase rotation survives. The dimensionful modulus breaks scale invariance. At $`\eta=0`$ the same background is still allowed.

The radial moduli are flat by design. They have linear waves with no dilaton overlap because the static gradient square contains no radial variables and the background phase velocities and Hessians vanish.

Write $`s=\delta\phi`$, $`u=v\delta\theta_-`$, $`w=v\delta\theta_+`$. The last square contributes $`-(b\partial_xu-ms)^2`$ to $`2{\cal L}_2`$ with $`b=2\sqrt\eta K/v^2`$ and $`m=4\sqrt\eta g v^2`$. Put $`D=d/v^4`$. The common wave has $`\omega^2=D|k|^4`$. In the $`(s,u)`$ sector the stiffness has diagonal entries $`A=m^2+c^2|k|^2`$, $`C=b^2 k_x^2+D|k|^4`$ and off-diagonal modulus $`mb|k_x|`$. Thus

```math
\omega_\pm^2=\tfrac12(A+C\pm\sqrt{(A-C)^2+4m^2b^2k_x^2}).
```

For $`\eta>0`$ the upper squared frequency is $`m^2+c^2|k|^2+b^2 k_x^2+O(|k|^4)`$. The determinant gives

```math
\omega_-^2=D|k|^4+(c^2b^2/m^2)|k|^2 k_x^2+O(|k|^6).
```

The lower dilaton weight is $`(\omega_+^2-A)/(\omega_+^2-\omega_-^2)=b^2 k_x^2/m^2+O(|k|^4)`$, exactly zero at transverse small momentum. The cancellation is a consequence of allowing the dilaton to relax at fixed relative strain. At $`\eta=0`$ the exact matrix instead gives just the linear dilaton $`\omega=c|k|`$ and two independent soft phases. The small-momentum expansion at fixed positive coupling is nonuniform as the gap closes.

## Switching only a cross interaction

The first action has a limitation. At $`\eta=0`$ both gradients are shift freedoms and the isolated phases have no selected pitch. This comparison turns off their entire coupling to the compensator. To isolate a cross interaction use the same kinetic and Hessian terms but replace the last term in $`2\mathcal L`$ with

```math
-B^2\phi^2\big(|L_1|^2+|L_2|^2-2\lambda L_1\cdot L_2\big),\qquad
L_a=\nabla\theta_a-(-1)^{a+1}g\phi^2\hat x,\quad 0\le\lambda\le1.
```

Here $`B>0`$ and the unit director $`\hat x`$ are fixed dimensionless parameters. The extra anisotropy is explicit. This term has weight three and nonnegative associated static energy. At $`\lambda=0`$ each isolated species prefers a helix and has a dilaton restoring force at zero momentum about its background. The only direct cross term is the one proportional to $`\lambda`$. Both species always share the compensator. At $`\lambda=1`$ the difference $`L_1-L_2`$ alone enters, so the common linear phase shift and its dipole charge are exact. Away from that point this symmetry is explicitly broken. The same background $`\theta_1=-\theta_2=gv^2x`$, $`\phi=r_a=v`$ minimizes each model with zero strain.

In the previous canonical variables the two strain contributions to the quadratic energy in the convention of $`2\mathcal L`$ are

```math
B^2(1-\lambda)|\nabla w|^2 + b_\lambda^2|\nabla u-\nu s\hat x|^2,\qquad
 b_\lambda^2=B^2(1+\lambda),\quad \nu=2\sqrt2\,g v^2.
```

Hence the common-phase squared frequency is $`B^2(1-\lambda)|k|^2+D|k|^4`$. The previous two-by-two eigenvalue formula applies with $`m=b_\lambda\nu`$, $`A=m^2+c^2|k|^2`$, $`C=b_\lambda^2|k|^2+D|k|^4`$ and off-diagonal modulus $`m b_\lambda |k_x|`$. In particular, writing $`b=b_\lambda`$,

```math
\omega_+^2=m^2+c^2|k|^2+b^2k_x^2+O(|k|^4),
```


```math
\omega_-^2=b^2k_y^2+D|k|^4+\frac{b^2k_x^2}{m^2}(c^2|k|^2-b^2k_y^2)+O(|k|^6).
```

For the second expression expand $`C-m^2 b^2 k_x^2/(A-\omega_-^2)`$. The lower dilaton weight is $`k_x^2/\nu^2+O(|k|^4)`$ by the same projector formula as before. The upper weight is its complement. At $`k_x=0`$ only the upper pole carries dilaton weight near zero. Going from $`\lambda=0`$ to one therefore multiplies the gap by $`\sqrt2`$, doubles the leading transverse squared velocity of the relative wave and changes the common phase from linear to quadratic dispersion. The leading purely longitudinal quartic coefficient and longitudinal low-pole dilaton weight are unchanged since $`b^2/m^2`$ is fixed.

## Context and sources

In response to the [review of #6637](https://github.com/OpenRSI-Foundation/physics-commons/issues/6637), I distinguish removal of locking from a comparison with separate helical energies held fixed. The problem draws on the broken-translation construction of Argurio et al. and the hybridization principle of 2412.10280. The model here locks a relative phase gradient to a dynamical scale, so both the gap and the sharing of the dilaton spectral weight can be evaluated explicitly.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5172) · [arXiv 2412.10280](https://arxiv.org/abs/2412.10280) · [arXiv 2107.03073](https://arxiv.org/abs/2107.03073)
