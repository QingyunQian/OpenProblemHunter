# A gravitating monopole and its stress form factor

I use a unit magnetic monopole in Einstein–Yang–Mills–Higgs theory. The flat-space particle is stable by a topological energy bound. In this example the long-range magnetic and massless Higgs stresses cancel in flat space. Their charges cease to balance once gravity is dynamical. In an isotropic, linearized-Einstein-tensor matching of the **full nonlinear solution**, the resulting $`D(-Q^2)`$ has a strictly positive $`1/Q`$ coefficient. I give a second matching that changes this coefficient.

## Bound configuration

Take signature $`(-+++)`$, gauge coupling one, an adjoint Higgs $`\phi`$ with no potential and action density

```math
\sqrt{-g}\left[\frac{\mathcal R}{16\pi G}
  -\frac14 F^a_{\mu\nu}F^{a\mu\nu}
  -\frac12 D_\mu\phi^a D^\mu\phi^a\right].
```

The unbroken $`U(1)`$ is the Maxwell sector. Its unit magnetic field tail and its backreaction are included. Adding a separate copy of that field would double count it. Use areal radius $`r`$, $`\hat x^a=x^a/r`$, and the standard magnetic ansatz

```math
\phi^a=H(r)\hat x^a,\quad A^a_i=\epsilon_{aij}\hat x^j(1-w(r))/r,\quad A^a_0=0,
```


```math
ds^2=-S^2 B\,dt^2+B^{-1}dr^2+r^2d\Omega^2,\qquad
 B=1-2a m(r)/r,\qquad a=4\pi G .
```

To specify the magnetic orientation in the square completion, I take $`D_i=\partial_i+[A_i,\cdot]`$, $`F_{ij}=\partial_iA_j-\partial_jA_i+[A_i,A_j]`$, with the color cross product as bracket, and $`\mathbf B_i^a=-\epsilon_{ijk}F_{jk}^a/2`$. In flat Cartesian coordinates, with $`P_i^a=\delta_i^a-\hat x_i\hat x^a`$,

```math
\mathbf B_i^a=\frac{1-w^2}{r^2}\hat x_i\hat x^a-\frac{w'}{r}P_i^a,\qquad
D_i\phi^a=H'\hat x_i\hat x^a+\frac{wH}{r}P_i^a .
```

This convention has positive flux through the asymptotic Higgs direction. Reversing the magnetic orientation also reverses the sign of the cross term in the square. Neither choice changes the energy density, pressure or extracted form factor. The metric function $`B`$ in the line element is a separate scalar.

Set $`H(\infty)=1`$ in mass units except when differentiating with respect to this value. Regularity and asymptotic conditions are $`w=1+O(r^2)`$, $`H=O(r)`$, $`m=O(r^3)`$ and $`0<S(0)<\infty`$ at the center, with $`w(\infty)=0`$, $`S(\infty)=1`$. The ADM mass is $`M=4\pi m(\infty)`$.

Put $`D_r=w'^2+r^2H'^2/2`$, $`V_r=(1-w^2)^2/(2r^2)+w^2H^2`$. Direct spherical reduction gives

```math
m'=B D_r+V_r,\quad S'/S=2a D_r/r,
 \qquad (S B w')'=S w[(w^2-1)/r^2+H^2],
 \qquad (S B r^2H')'=2S w^2H . \tag{1}
```

In particular the local orthonormal energy density and the two principal pressures are

```math
\rho=(B D_r+V_r)/r^2,\quad p_r=(B D_r-V_r)/r^2,\quad
 p_\perp=\frac{(1-w^2)^2}{2r^4}-\frac{B H'^2}{2}. \tag{2}
```

The equation for $`S`$ follows from $`\rho+p_r`$. No density or equation of state is inserted.

At $`a=0`$ take

```math
w_0=r/\sinh r,\qquad H_0=\coth r-1/r,\qquad
 m_0=H_0(1-w_0^2),\quad S_0=1 .
```

Indeed $`w'_0=-w_0H_0`$ and $`r^2 H'_0=1-w_0^2`$, so $`p_r=p_\perp=0`$ pointwise, and $`M=4\pi`$. The full static flat energy is the integral of $`\tfrac12|{\bf B}^a-D\phi^a|^2`$ plus the surface flux $`4\pi`$ in this unit sector, ensuring a stable localized particle without gravity.

Use the regular branch continued from these data. Its existence for sufficiently weak nonzero gravitational coupling is the gravitating BPS monopole theorem of [Oliynyk, Sec. 8, Theorem 8.3 and Corollary 8.4](https://arxiv.org/pdf/0810.3735). In static purely magnetic equations the weak-gravity limit can equivalently be taken by sending $`G/c^4`$ to zero after normalizing the time coordinate. On this branch spherical areal coordinates are regular and $`B,S>0`$. The term BPS here denotes the matter theory and flat starting solution. The gravitating fields obey (1), without imposing first-order flat equations.

The accompanying boundary-value integration gives actual profiles by solving (1), including an exterior patch with $`x=1/r`$ down to $`x=0`$. For example at $`a=0.10`$ it gives $`m(\infty)\simeq0.9853500`$ and scalar charge $`q\simeq0.9560991`$ defined below. The analytical result only needs the weak-gravity branch. The numerical illustrations do not specify a rigorous endpoint of existence.

## Scalar charge and the sign of the tail

Let $`\mu(a)=m(\infty)`$ for Higgs vacuum value one. Define

```math
q=\lim_{r\to\infty}SB r^2H' .
```

The decaying $`w`$ mode is exponentially small since the vector has nonzero asymptotic mass. The last equation of (1) then gives $`H=1-q/r+O(r^{-2})`$. There is a useful exact relation

```math
\mu'(a)=-I,\qquad I=\int_0^\infty\frac{2m S D_r}{r}\,dr>0,
 \qquad q=\mu-2a I . \tag{3}
```

To derive it vary the first equation of (1), allowing $`a`$ and the boundary value $`v=H(\infty)`$ to change. Multiplication by $`S`$ absorbs the variation of $`m`$ in $`B`$. Integrating the variations of $`w',H'`$ by parts, the profile terms cancel by their equations and leave

```math
\delta m(\infty)=
 [2SBw'\delta w+SBr^2H'\delta H]_0^\infty-I\,\delta a
 =q\,\delta v-I\,\delta a .
```

Scaling $`r\mapsto vr`$, $`H\mapsto vH`$ in the unit-vacuum solution gives $`m(\infty;a,v)=v\mu(av^2)`$. Thus $`q=\mu+2a\mu'`$. The integral is convergent at both ends and positive for a nontrivial regular branch. In particular $`0<q<\mu<1`$ at small $`a>0`$ by continuity from one. The pressures in (2) consequently have leading $`p_r=(q^2-1)/(2r^4)`$ and $`p_\perp=-p_r`$ up to $`O(r^{-5})`$.

## Matching to the momentum-transfer tensor

Use asymptotically Cartesian isotropic coordinates with radius $`R`$, time normalized at infinity and spatial scale fixed by $`r/R\to1`$. Write $`ds^2=-A\,dt^2+C\,d{\bf X}^2`$, $`r=R\sqrt C`$ and $`dr/dR=r\sqrt B/R`$. Let $`b=GM=a\mu`$. Equations (1) imply

```math
B=1-2b/r+a(1+q^2)/r^2+O(r^{-3}),\quad
 S=1-aq^2/(2r^2)+O(r^{-3}).
```

Consequently, in isotropic radius,

```math
A=S^2B=1-2b/R+(2b^2+a)/R^2+O(R^{-3}),
```


```math
C=1+2b/R+[3b^2-a(1+q^2)]/(2R^2)+O(R^{-3}).
```

The scalar charge cancels from the order-$`r^{-2}`$ temporal coefficient in areal gauge, but contributes to the spatial metric.

Define the total effective stress by $`\tau_{\mu\nu}=G^{(1)}_{\mu\nu}[h]/(8\pi G)`$ where $`h=g-\eta`$ is taken from the exact solution, and $`G^{(1)}`$ is the flat linearized Einstein operator. Equivalently move all nonlinear terms of Einstein's equation to the source side. This is a choice of gravitational stress, conserved by the flat linearized Bianchi identity. It reproduces the ADM mass by the surface flux. It also defines a linear external-source matching by pairing $`\tfrac12\int \tau^{\mu\nu}\delta h^{\rm ext}_{\mu\nu}`$ with smooth compactly supported test perturbations in this frame. For a static spherical field,

```math
\tau_{ij}=\frac{(\partial_i\partial_j-\delta_{ij}\nabla^2)F}{16\pi G},
 \qquad F=h_{00}-(C-1)=2-A-C .
```

Use the spatial Fourier transform with no prefactor and the static Breit normalization

```math
\widetilde\tau_{ij}(\mathbf Q)=
 (Q_iQ_j-\delta_{ij}Q^2)\frac{D(-Q^2)}{4M},\qquad Q=|\mathbf Q|.
```

Then $`D=-M\widetilde F/(4\pi G)`$. Multiplication by the usual recoil factor $`\sqrt{M^2+Q^2/4}/M`$ would not affect the leading singularity. There is no $`1/R`$ term in $`F`$, and

```math
F=-\frac{7b^2+a(1-q^2)}{2R^2}+O(R^{-3}).
```

Since $`\widetilde{R^{-2}}=2\pi^2/Q`$, the result is

```math
\boxed{\ D(-Q^2)=
 \frac{\pi M}{4GQ}\,[7(GM)^2+4\pi G(1-q^2)]
 +O(1+|\log Q|).\ } \tag{4}
```

Here momenta are in the chosen Higgs units. The logarithmic error bound follows by splitting the radial transform at $`R=1/Q`$ and using $`|\sin(QR)/(QR)|\le\min(1,1/(QR))`$. The regular center changes only bounded terms. Equations (2)–(3) show why using just a Coulomb field or an imposed density would miss an order of cancellation. In particular the square bracket is $`(7+6I(0))a^2+o(a^2)`$, with $`I(0)\simeq0.1467501`$ from the explicit flat profiles. The coefficient of $`1/Q`$ tends to zero with gravity, as required here.

## Dependence on stress definition

In the same coordinates use the field variable $`h^{(\lambda)}_{\mu\nu}=h_{\mu\nu}+\lambda h_{\mu\alpha}\eta^{\alpha\beta}h_{\beta\nu}`$ in the linearized operator, assigning the compensating terms to the nonlinear equations. This is a local change equal to identity to first order at infinity. The new total stress is flat-conserved and has the same ADM mass. But $`F`$ changes by $`-8\lambda b^2/R^2+O(R^{-3})`$. Hence (4) has $`7`$ replaced by $`7+16\lambda`$. One can even cancel the leading coefficient for a chosen configuration. This is a change of source convention. It does not change the metric, (2), the asymptotic charges or a physical scattering experiment with all couplings transformed consistently. In contrast a smooth compactly supported improvement of $`F`$ changes only an analytic part of $`D`$ near zero.

This distinguishes the long-range solution of the coupled system from the assignment of gravitational stress to an extended object's form factor. It addresses the nonlinear example left outside the linearized discussion in [Stress in static force fields and the sign of the D-term](https://arxiv.org/abs/2609.33151).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
