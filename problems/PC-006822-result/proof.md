# Cycle-integrated self four-force of a prescribed periodic two-lobe current

Partial result for a period-integrated electromagnetic self-force with a fixed outer boundary in the mean rest frame. A time-resolved retarded force balanced against radiation and changing field momentum remains open.

The dimensionless mean outgoing power and axial momentum are about 1.268815 and 0.552818 for the specified polarization profiles. These numbers are independent of the uniform static charge density. They persist even at arbitrarily small internal speeds as that density is raised. The laboratory impulse is obtained by a Lorentz transformation. There is no inferred dependence on a relativistically moving outer boundary.

## Source in a mean rest frame

Use rationalized vacuum units $`c=\epsilon_0=1`$, angular frequency one, phasors $`e^{-it}`$. Write $`f=(1-|x|/a)_+(1-|y|/b)_+(1-|z|/c_0)_+`$ for $`(a,b,c_0)=(0.8,0.55,0.35)`$. Center copies $`f_1,f_2`$ at $`z=-d/2,+d/2`$ with $`d=1.3`$. Put

```math
P=P_0\hat x(f_1+i f_2),\quad \rho=\rho_b-\Re[e^{-it}\nabla\cdot P],\quad J=\Re[-i e^{-it}P].
```

Here $`P_0>0`$ and $`\rho_b=1.7P_0`$ in the bounding rectangular solid and zero outside. Conservation holds distributionally. In each lobe the subtracted charge and speed numerator have quadrature temporal factors. Thus $`\rho-|J|\ge P_0(1.7-\sqrt{a^{-2}+1})>0`$ inside. Local speeds approach $`1/\sqrt{1.7^2-a^{-2}}>0.86`$ near the middle from one side. The dipole varies as $`\cos t+\sin t`$, while the xz charge moment varies as $`d(-\cos t+\sin t)/2`$ in the same units $`p_0=P_0abc_0`$. The charge centroid accelerates and the central second moment changes. Boost this entire four-current along positive z at speed 0.8 by transforming both argument and components. The motion is neither rigid nor spherical.

## Volume calculation

Period-average the retarded Lorentz force density including charge. The stationary charge has zero net self force by exchange and all cross-frequency products average to zero. For the harmonic part integration by parts using Faraday gives

```math
\bar F_i=\tfrac12\Re\int P_j^*\partial_i E_j,\qquad
\bar W=-\tfrac12\Im\int P^*\cdot E,
```

where $`W`$ is work on matter. Use $`E=(I+\nabla\nabla)e^{ir}/(4\pi r)*P`$. Differentiating the real Green part naively gives nonintegrable terms from the Coulomb Hessian and its derivative, including the delta contact and derivative of contact. With a common smooth cell regularization the real part is self-adjoint and its spatial derivative skew-adjoint. Thus these parts vanish from the two integrated expressions before removal of the regulator. Equivalently move derivatives to smooth basis functions and exchange testing and source indices. The imaginary part, including the radiation self term, stays. At individual instants this cancellation is insufficient. Keep the real retarded action, evaluate Coulomb terms as distributions or integrate by parts with smooth elements, and include the time derivative of the field momentum in a finite control volume.

For the x polarization put $`s=|r|^2`$, $`H(s)=\sin\sqrt{s}/\sqrt{s}`$ and

```math
K=H+2H'+4x^2H'',\quad K_z=2z(H'+2H''+4x^2H''').
```

The imaginary xx Green entry is $`K/(4\pi)`$, with $`K(0)=2/3`$ and $`K_z(0)=0`$. Mesh each tent by local midpoint cells weighted by its normalized mass. Let $`X,Y`$ be independent offsets with these weights and $`D=X-Y`$. In units $`p_0^2/(8\pi)`$ the outward rates, opposite to self work and force, are

```math
U=2\mathbb E K(D),\qquad Z=-2\mathbb E K_z(D+d\hat z).
```

The cross-energy cancels by the quarter phase. The two cross-force terms add and the other components vanish by symmetry. The code groups pairs by their grid offset, uses reflection and evaluates the entire series through degree 14. Here $`s<8`$ so the omitted terms, including the differentiated combinations, are below $`10^{-13}`$ by the factorial denominator. Composite midpoint error is second order on aligned tent half-cells.

## Independent balance

The outgoing transverse far field has normalized intensity weight

```math
(1-n_x^2)(2+2\sin(d n_z))\prod_{\alpha=x,y,z}\operatorname{sinc}^4(a_\alpha n_\alpha/2),
```

where $`(a_x,a_y,a_z)=(a,b,c_0)`$ and sinc is unnormalized. This follows from the exact triangle Fourier transform and the radiation projector. Its spherical mean and the mean multiplied by $`n_z`$ give $`U,Z`$. Indeed the mean of $`e^{in\cdot r}`$ is $`H`$, proving agreement analytically by differentiation. Over a full period the bound field returns to itself. Outgoing flux plus mechanical impulse is zero by Maxwell balance.

|resolution|U|Z|
|---|---|---|
|volume 8|1.26685709|0.55212857|
|volume 16|1.26832588|0.55264549|
|volume 32|1.26869289|0.55277468|
|angular 480 by 960|1.26881362|0.55281435|

The rest-frame mechanical impulse is $`-2\pi p_0^2(U,0,0,Z)/(8\pi)`$. In the boosted frame replace $`(U,Z)`$ by $`\gamma(U+0.8Z,Z+0.8U)`$ for the corresponding spacetime cell. For a lab rate divide by the lab recurrence time $`2\pi\gamma`$ including the translation of the body. Periodicity permits sliding the time endpoints at each material-frame location to lab simultaneity planes. The emitted four-momentum transforms oppositely. Finally coinciding point lobes in quadrature give $`U=4/3,Z=0`$, the dipole power $`|\sqrt2 p_0|^2/(12\pi)`$, providing a normalization check.

## Dependence on the static background

For $`\rho_b=B P_0`$, $`B>\sqrt{1+a^{-2}}`$, the maximum possible local speed is bounded by $`1/\sqrt{B^2-a^{-2}}`$. Maximize $`|\sin t|/(B-a^{-1}|\cos t|)`$ over the phase of a lobe. This speed tends to zero at fixed polarization as $`B`$ increases. The stationary field does not radiate, and its cross terms with the monochromatic field have zero temporal mean. This explains why the quoted dimensionless numbers are independent of $`B`$.

At an instant even the force of the oscillatory field on the uniform charge includes $`\rho_b\Re[e^{-it}\int_{\rm body}E_1\,d^3x]`$. It cannot be estimated from the mean recoil. With a fixed enclosing volume in this frame the mechanical force equals the surface integral of Maxwell stress minus the derivative of stored electromagnetic momentum. Only the latter's integral over a complete cycle vanishes automatically by periodicity. The benchmark has a fixed external shape and time-varying internal current. Boosting its cycle impulse supplies no independent speed-dependent material response.

## Context and sources

[Reid et al., arXiv:1708.01985, Eqs. (9b)–(13)](https://arxiv.org/abs/1708.01985) already give the averaged force, cancellation by reciprocity and the nonsingular imaginary Green kernel including the short-distance limit. I apply that formula to the stated trilinear two-lobe current and compare its discretization with a separate continuous far-field transform. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6822) · [arXiv 1708.01985](https://arxiv.org/abs/1708.01985)
