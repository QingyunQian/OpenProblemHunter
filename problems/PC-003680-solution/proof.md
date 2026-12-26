# Fixing the forward coefficient by the monodromy of the two impact tails

Write $`x_M=\pi(2h_F-h_M)`$, $`p_n=e^{i(2n-1)x_M}`$. In the endpoint and one-line framing conventions of the question the coefficient of the identity is

```math
\boxed{C_M^{(n)}=p_n\cos x_M
 =\tfrac12\left(e^{2inx_M}+e^{2i(n-1)x_M}\right).}
```

In particular there is no extra relative phase. The key is that a **ratio** of two separated-packet matrix elements is a closed braid, while their **difference** can be measured off the forward delta. Except for trivial monodromy these two pieces of information fix the delta uniquely.

I use the massive CS scattering setting of [Mehta et al., Sec. 4.4 and App. A](https://arxiv.org/pdf/2210.07272). The long-distance theory of separated charged lines is the infrared CS theory at the physical levels defining $`h`$, with no additional gapless force. Use ordered particle and antiparticle legs, strip the overall momentum delta and external free propagation, and keep one-line framings fixed. I take the analytic crossing rule of the question as input. No extension of that rule to delta functions is assumed.

## The closed-braid measurement

Normalize angular convolution with $`d\theta/(2\pi)`$ and denote by $`s_\ell`$ the Fourier multipliers of the elastic kernel in channel $`M`$. Denote the two large-angular-momentum limits by $`L_\pm`$. Equivalently take packets shifted to large positive and negative impact parameters. One can average over a packet of partial waves with mean $`\pm J`$, width tending to infinity but $`o(J)`$, at fixed nonzero center-of-mass momentum $`p`$. All limiting equations below are unchanged by this averaging. Choose the names of the two tails so that the $`+`$ path followed by the reverse of the $`-`$ path gives the monodromy $`e^{2ix_M}`$, as in [App. A, (A.8)–(A.10)](https://arxiv.org/pdf/2210.07272). Reversal interchanges both signs.

Here is the field-theory input in this limit. The relative impact distances grow as $`J/p`$. The two alternatives are transmission on opposite sides, without any short-distance collision. After one-particle normalization, local couplings between the lines disappear in the large separation limit by massive clustering. For example an exponentially ranged exchange at nonzero relative speed $`v`$ has an integrated bound proportional to

```math
\int_{\mathbb R} dt\,\operatorname{poly}(r)e^{-\mu r},
 \qquad r=\sqrt{(J/p)^2+v^2t^2},
```

which tends to zero. Local terms on an individual straight line renormalize its one-particle propagation. The surviving nonlocal transport is the CS Wilson-line transport. This is the usual infrared separation argument for the anyonic scattering kernel, applied at large distance, with no low-velocity expansion. One may use packets whose transverse widths diverge but are small compared with the impact parameter, so local structure of each dressed particle does not resolve the other.

Use identical endpoint comparison paths for the two transmissions. In the ratio they cancel, as do individual line normalizations. Gluing the two paths with one reversed gives **one full mutual winding**, with no self-twist. Projecting by the $`F,\bar F\to M`$ trivalent vertex is scalar since the fusion multiplicity is one. The ribbon balancing identity gives $`\theta_F\theta_{\bar F}/\theta_M`$ for this orientation, where $`\theta_R=e^{2\pi i h_R}`$. Thus

```math
L_+=e^{2ix_M}L_- . \tag{1}
```

This uses neither the absolute reference phase of a half-braid nor a choice of square root of a monodromy. In particular it holds separately for every branch. Unitarity of the two tails alone would be weaker.

## What the analytic part measures

Use the principal-value extension for the pole in the remainder, assigning **all** point-supported forward terms to $`C`$. In unit angular normalization the canonical analytic kernel $`i\tau_M`$ contains

```math
-\sin x_M\,\operatorname{PV}\cot(\theta/2).
```

Recall the derivation in [Mehta et al., (A.15)–(A.18)](https://arxiv.org/pdf/2210.07272). In the symmetric reference frame the two open half turns give $`e^{\pm ix_M}`$: the WZW fusion factor has power $`h_M-2h_F`$ in the relative coordinate, continued by the two opposite half turns, with identical straight-line normalization. Subtracting the two tails removes the unknown forward coefficient. The Fourier multipliers of $`\operatorname{PV}\cot(\theta/2)`$ are $`-i\,\operatorname{sgn}\ell`$, so this difference specifies the displayed pole. Short-range terms have vanishing impact tails. The same normalization follows by crossing the **particle–particle pole**, as checked below. In particular we are not assuming a value of the identity coefficient on the transported branch.

The given analytic crossing factor multiplies the pole as it multiplies the rest of the off-forward kernel. A distribution supported at the forward point can only introduce a multiple of the delta here: derivatives would give polynomially unbounded partial waves, forbidden for an elastic block of a unitary scattering operator. Consequently

```math
L_\pm=C_M^{(n)}\ \pm i p_n\sin x_M . \tag{2}
```

Combining (1) and (2), if $`e^{2ix_M}\ne1`$,

```math
C_M^{(n)}
 =i p_n\sin x_M\,\frac{e^{2ix_M}+1}{e^{2ix_M}-1}
 =p_n\cos x_M.
```

This includes $`\cos x_M=0`$, where no forward identity survives. A putative additional forward contact term shifts the two tails equally and violates (1).

### Trivial monodromy

If $`x_M\in\pi\mathbb Z`$, (1) and (2) alone cannot fix an absolute phase. Here one can perform the separated-line evaluation directly. The in/out order of two widely separated transmitting particles reverses along the collision axis. Closing by the endpoint comparison of the question (the odd half-turn joining of [Sec. 4.4, Fig. 31](https://arxiv.org/pdf/2210.07272)) therefore gives an **even** number of half turns. In the two alternatives an odd comparison path is joined to a positive or negative half turn. The resulting pair of closed transports consists of consecutive powers of the mutual monodromy. With identity propagation normalized to one, a zero-winding joining contracts to two uncrossed lines. In a projector matrix element the trace of the channel projector cancels its norm squared $`d_M`$. Every winding now has that same value, one. This calculation only involves separated Wilson lines, with the endpoints paired in the prescribed branch and the external framings unchanged. Thus $`C=1=p_n\cos x_M`$ even when each of the two factors on the right is $`-1`$. The elementary example $`x_{\rm Adj}=0`$ in Type I $`U(N)`$ is included. A further independent rephasing of an external asymptotic state is a change of convention.

## Finite-rank pole check

This also checks the normalization of the analytic input independently of a proposed crossed identity. For $`N\ge2`$ set $`t=\pi/\kappa`$ and $`b=Nt-2\pi h_F`$. With Casimir lifts of the weights, [Eqs. (F.1)–(F.8)](https://arxiv.org/pdf/2210.07272) give

```math
x_s=b-t,\quad x_a=b+t,\quad x_I=Nt-b,\quad x_{\rm Adj}=-b .
```

For example $`b=t/N`$ in $`SU(N)`$ and $`b=0`$ in Type I. In computing $`x_s,x_a`$ one must keep the common shift $`b`$ from the weights, including the charge-two Abelian part when present.

Use the ordered crossing $`1,2\to3,4`$ to $`1,\bar3\to4,\bar2`$, with the usual external statistics and polarization factors stripped. The crossed forward pole comes from the exchanged, or backward, particle–particle pole. The exchange eigenvalues of the two color projectors are $`+1,-1`$ in the phase-stripped tensor convention. The kinematic pole also changes sign. Indeed up to a common normalization $`\sqrt{s}\cot(\theta/2)`$ is $`2\epsilon(p_1,p_2,p_3)/(p_1-p_3)^2`$ in mostly-minus convention. For the exchanged pole replace $`p_3`$ by $`p_4`$. Crossing gives the same denominator but

```math
\epsilon(p_1,-p_3,p_4)=-\epsilon(p_1,p_2,p_4).
```

Equivalently one can do this check with scalar external states, since the separated Wilson transport is spin independent after one-line factors are stripped. In units of the common negative cotangent kernel the two inputs are therefore $`r_s=-\sin(b-t)`$ and $`r_a=\sin(b+t)`$. Applying the phase-free projector crossing matrix (4.22) gives exactly

```math
\frac{[N+1]_q r_s+[N-1]_q r_a}{[2]_q}=\sin(Nt-b),\qquad
 \frac{r_s-r_a}{[2]_q}=-\sin b ,
```

by $`[m]_q=\sin(mt)/\sin t`$. Use only allowed channels. In particular at positive level one the absent symmetric channel has zero coefficient in the surviving row. These are residue identities, so no analytic continuation of an identity distribution is involved.

The result is channelwise. A change of transport of the basis must also be made on state preparation and measurement if coherent channel superpositions are compared. It does not implement a physical extra braid on one arm of an interferometer. The [direct conformal-line calculation, Sec. 2.2](https://arxiv.org/pdf/2612.24326) provides a related forward-term check in a different scattering setup. The argument here uses the finite-level monodromy of the massive two-particle problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
