# Relative helical locking gives a gapped dilaton and a soft anisotropic pole

Explicit two-species scale-invariant effective action with a common dipole symmetry in two spatial dimensions.

A positive relative-gradient square gaps the zero-momentum dilaton. The lower branch has quartic squared frequency, with dilaton residue proportional to longitudinal momentum squared. Turning off hybridization restores an unmixed linear dilaton.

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

## Context and sources

The problem draws on the broken-translation construction of Argurio et al. and the hybridization principle of 2412.10280. The model here locks a relative phase gradient to a dynamical scale, so both the gap and the sharing of the dilaton spectral weight can be evaluated explicitly.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5172) · [arXiv 2412.10280](https://arxiv.org/abs/2412.10280) · [arXiv 2107.03073](https://arxiv.org/abs/2107.03073)
