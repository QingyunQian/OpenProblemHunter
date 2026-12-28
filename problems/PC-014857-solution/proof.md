# Strip damping for a torque-free base at flow alignment ν₁ = 1

All base-drag calculations and tabulated η = 1 poles, including damping 0.16551 c/W, assume ν₁ = 1. The shear coefficient (ν₁ − 1)/2 is −1/4 at ν₁ = 1/2. Only at unity can this torque be dropped for nonzero shear.

**Prediction.** In the leading, compressible, extreme-Stokes theory the rate at zero longitudinal wave number is positive and proportional to $`1/W`$. A uniform orienting field can match a width-dependent damping scale. It cannot reproduce the transfer function. For instance, the strip has **zero** steady mean heading in response to a small, constant transverse torque in the leading equations. A density tilt balances the torque. A homogeneous flock driven against a uniform aligning field instead has a nonzero static susceptibility.

I give the boundary model, a decay estimate, a pole calculation with a check on which mode is slowest, and a qualification about fluid inertia. The last point matters if “rate” means a strict infinite-time exponential at fixed viscosity.

## 1. Which velocity is being confined?

Use $`x`$ along the strip, $`0<y<W`$, liquid in $`Z>0`$, and write $`\theta=p_y`$ to linear order. I use the constitutive laws leading to [Sarkar, Basu and Toner, Eqs. (III.38)–(III.52)](https://arxiv.org/pdf/2102.02534). The strip is wide on microscopic and slip scales. The active layer alone ends at the walls. The exposed substrate is at rest, the liquid has no normal flow at its base, and the perturbation decays with height. I take an ordered, reflection-symmetric state with positive damping $`\gamma`$ and positive squared sound speed $`c^2=\sigma_t\rho_c v_\rho`$. Use specular reflection in the hydrodynamic sense of vanishing normal particle current. In this first-gradient closure the transverse current is $`\rho_c v_\rho\theta`$, so $`\theta`$ has zero endpoint values. There is no simultaneous imposed Dirichlet condition on density. I omit noise in the retarded response.

There are two relevant boundary effects.

* Denote extension by zero by $`E`$, restriction by $`R`$, and put $`A=R|D_y|E`$, with full-line symbol $`|\ell|`$. In a half-space, a tangential Fourier velocity perpendicular to the in-plane wave vector has height factor $`e^{-pZ}`$, where $`p`$ is the magnitude of that wave vector. The parallel velocity has factor $`(1-pZ)e^{-pZ}`$ by incompressibility and zero normal velocity at the plane. Thus minus the normal derivative has matrix $`pI+\mathbf p\mathbf p^T/p`$. At longitudinal wave number $`k=0`$ the leading transverse slip $`v_0 E\theta`$ incurs **twice** the stress multiplier of a longitudinal slip.
* If the ordered slip $`v_0`$ itself terminates at the strip edges, its first correction in the interior is $`-\mu\eta_f v_0 A1`$, where $`\mu`$ is the slip mobility and $`\eta_f`$ is the liquid viscosity. A torque proportional to the velocity projected perpendicular to the local heading contains $`v_y-\theta v_x^{\rm base}`$. Thus one must subtract the longitudinal base drag once. If the homogeneous background velocity is held fixed when restricting the already linearized perturbation equations, omit just this subtraction.

Explicitly, for the first choice one can start with the two slip components $`v_0(1,\theta)`$ on the strip and zero outside. Apply the preceding traction law once in the source's slip relation (III.38)–(III.39). At $`k=0`$, the stress contribution to $`v_y-\theta v_x^{\rm base}`$ is $`-\mu\eta_f v_0(2A\theta-\theta A1)`$. Gradients of the slip correction are of next order in the interior. The pressure and density dependence of the local speed give the source's $`\sigma_t`$. In particular this model can be realized without a base shear torque by taking $`\nu_1=1`$ in (III.50). I do not apply a gradient expansion across a molecular discontinuity. I specify the leading sharp-edge model by its quadratic form on zero-trace functions below. The singular edge potential is then integrable against the mode intensity. A resolved wall layer or a separately applied wall torque could change coefficients.

Use the rescaled density $`r=\sigma_t\delta\rho/c`$. With a transverse torque $`f`$ per unit time the resulting equations at $`k=0`$ are

```math
r_t=-c\theta',\qquad \theta_t=-c r'-\gamma B\theta+f,\qquad
 B=2A-\eta V,\qquad V(y)=A1=\frac1\pi\left(\frac1y+\frac1{W-y}\right).
 \tag{1}
```

Here $`\eta=1`$ includes base drag, $`\eta=0`$ holds the base fixed, and $`\gamma=\alpha\mu\eta_f v_0`$ in the torque model. Both cases have the same scaling. In particular replacing $`|D_y|`$ by the square root of the interval Dirichlet Laplacian would impose a different exterior-fluid problem.

## 2. Exponential relaxation and the longitudinal limit

For $`g\in H^1_0(0,W)`$ the full-line Fourier form or its real-space difference integral gives

```math
\langle g,Ag\rangle=\frac{1}{2\pi}\int_I\!\int_I
  \frac{|g(y)-g(s)|^2}{(y-s)^2}\,dy\,ds+\int_I V|g|^2,\qquad I=(0,W).
```

The last term comes from integrating over the two exterior half-lines. Consequently

```math
\frac{4(2-\eta)}{\pi W}\|g\|^2\le \langle g,Bg\rangle
 \le 2\|g\|\|g'\|,\qquad
 \|Bg\|\le C\|g'\|,\quad C=2+4/\pi. \tag{2}
```

The upper estimates follow from Parseval on $`Eg`$ and the two one-sided Hardy inequalities.

The conserved constant density has zero heading. Subtract it and put $`u(y)=-c^{-1}\int_0^y r(s)\,ds`$. Then $`u`$ vanishes at both ends, $`u_t=\theta`$, and

```math
u_{tt}+\gamma B u_t+c^2 L u=f,\qquad L=-\partial_y^2\ \text{(Dirichlet)}. \tag{3}
```

This system is dissipative on the usual energy space $`H^1_0\times L^2`$. For any real $`z>0`$ the resolvent reduces to the coercive form of $`P(z)=z^2+\gamma zB+c^2L`$ on $`H^1_0`$. Its solution has $`Lu\in L^2`$ for an $`L^2`$ right hand side by (2), giving the maximal dissipative generator with domain $`(H^2\cap H^1_0)\times H^1_0`$. This justifies the following energy argument by approximation.

Write $`E_0=\|u_t\|^2+c^2\|u'\|^2`$. At zero forcing,

```math
\mathcal E=E_0+2\delta\operatorname{Re}\langle u,u_t\rangle+\delta\gamma\langle u,Bu\rangle,\quad
 \dot{\mathcal E}=-2\gamma\langle u_t,Bu_t\rangle
       +2\delta(\|u_t\|^2-c^2\|u'\|^2).
```

Choose $`\delta=W^{-1}\min(\pi c/2,2(2-\eta)\gamma/\pi)`$. Poincaré's inequality and (2) give

```math
E_0/2\le\mathcal E\le(3/2+2\delta\gamma W/(\pi c^2))E_0,
 \qquad \dot{\mathcal E}\le-2\delta E_0 .
```

This proves decay even for superposed modes. For a normalized eigenfunction $`g`$ the scalar identity is $`z^2+\gamma z\langle B\rangle+c^2\|g'\|^2=0`$. In particular every nonreal pole has damping at least $`2\gamma(2-\eta)/(\pi W)`$, and any real pole has damping at least $`\pi c^2/(2\gamma W)`$ by the product and sum of the two scalar roots.

Both $`A`$ and $`V`$ scale exactly as $`1/W`$. Dilation $`y/W,ct/W`$ removes $`W`$ from the unforced problem. Thus the entire set of poles scales as $`c/W`$ at fixed $`\gamma/c`$. Even without identifying an individual pole, a decay time defined by the integral of the squared mean heading following a unit uniform kick is finite, strictly positive by strong continuity, and exactly $`W/c`$ times a dimensionless function.

At nonzero $`k`$ use the linearized equations (III.51)–(III.52) with the same exterior convention. The sector with symmetric $`\theta`$ and antisymmetric $`r`$ is invariant by reflection. It contains the mean-heading response and excludes the conserved density. The changes to the diagonal stress and the cross stress are bounded by

```math
0\le\sqrt{k^2+\ell^2}+\frac{\ell^2}{\sqrt{k^2+\ell^2}}-2|\ell|\le |k|,
 \qquad |k\ell|/\sqrt{k^2+\ell^2}\le |k|.
```

Restriction and extension are contractions, and the advective terms are also $`O(|k|)`$. At fixed width the semigroup therefore retains exponential decay for small enough $`|k|W`$ by variation of constants. Its finite-time impulse response converges, and so does the integrated time by uniform exponential domination. Isolated simple poles persist by resolvent perturbation. A slow longitudinal **density** wave in the opposite sector cannot be counted as a nearly free global rotation.

## 3. A resolved slow pair

For a quantitative example take $`W=c=1`$, $`\gamma=0.1`$. The following argument identifies the slowest poles in the heading sector without assuming the lowest sine diagonalizes the stress.

On $`|z-i\pi|=\pi/2`$,

```math
\|\gamma z B(z^2+L)^{-1}\|
 \le\gamma C\sup_{j\ge1}\frac{|z|j\pi}{|z^2+(j\pi)^2|}\le 2\gamma C<1 .
```

For $`j=1`$ use $`|z+i\pi|\ge|z|`$, and for $`j\ge2`$ use $`|z|\le1.5\pi`$. The generator has compact resolvent by the domain above. Continuously switching on the damping keeps this circle in the resolvent set, so the Riesz projection has rank one throughout. The eigenfunction is symmetric about mid-strip, as at zero damping. The conjugate circle works too.

For details of a separation bound, normalize the symmetric eigenfunction as $`g=a e_1+w`$ with $`e_j=\sqrt2\sin(j\pi y)`$, $`w\perp e_1`$, and set $`\rho=|z|/\pi`$. There are no real poles since $`\gamma\langle B\rangle\le0.2\|g'\|<2\|g'\|`$. Thus $`\|g'\|=\pi\rho`$. Within the circle, project the equation onto the odd indices $`j\ge3`$ and use (2) to obtain

```math
\|w\|\le b,\qquad \|w'\|\le 3\pi b,\qquad
 b=\frac{\gamma C\rho^2}{9-\rho^2}.
```

For the second bound the largest $`j/(j^2-\rho^2)`$ is at 3. Starting at $`\rho\le1.5`$ and updating $`\rho\le\sqrt{1+9b^2}`$ twice yields $`b<0.042`$. In particular the overlap with $`1`$ cannot vanish, since $`\langle1,e_1\rangle=\sqrt8/\pi`$. Also

```math
\langle B\rangle\le B_{11}+2C\pi b+6\pi b^2 < B_{11}+0.90 .
```

Here $`B_{11}<3.32`$ for $`\eta=1`$ and $`B_{11}<4.87`$ for $`\eta=0`$, from the integral formulas below (also bounded directly by the alternating series of $`\mathrm{Si}`$ and $`\mathrm{Cin}`$).

For any other upper-half-plane pole in this sector the first row of the pencil gives

```math
|a|\le \gamma C\pi |z|/|z^2+\pi^2|\le2\gamma C,\qquad
 \rho\ge\sqrt{9-8|a|^2}.
```

Now $`\rho>2.35`$. Twice update $`|a|\le\gamma C\rho/(\rho^2-1)`$ followed by the lower bound on $`\rho`$. This gives $`|a|<0.126`$ and hence $`|\int g|\le |a|\sqrt8/\pi+\sqrt{1-8/\pi^2}<0.55`$.

To turn this into a damping comparison, the harmonic extension of $`Eg`$ has total Dirichlet energy $`\langle A\rangle`$ in the upper half-plane. Restrict to the vertical strip and minimize again, freeing the two vertical sides. Cosine expansion gives the Neumann square-root form, with the constant mode allowed free of charge. For symmetric $`g`$ the first nonconstant index is 2. Therefore

```math
\langle B\rangle\ge (2-\eta)\langle A\rangle
 \ge (2-\eta)2\pi(1-|\textstyle\int g|^2) > (2-\eta)4.37 .
```

Since damping is $`\gamma\langle B\rangle/2`$, the isolated pair is strictly slowest among the poles in this sector in both examples. The symmetric pencil has transpose left eigenfunction $`g^T`$ at a simple root. Its residue in the uniform-input, uniform-output response is proportional to $`(\int g)^2`$, so both poles are visible.

For reproduction, let $`a=j\pi`$, $`b=l\pi`$ for **odd** indices and put $`F(a)=\int_0^a(1-\cos x)\,dx/x=\mathrm{Cin}(a)`$. Then

```math
\begin{aligned}
 A_{jl}&=\frac{4ab}{\pi}\frac{F(a)-F(b)}{b^2-a^2}\quad(j\ne l),&
 A_{jj}&=\frac{2}{\pi}(a\,\mathrm{Si}(a)-2),\\
 V_{jl}&=\frac{2}{\pi}[F(a+b)-F(|a-b|)] .
 \end{aligned}
```

For example $`\widehat{Ee_j}(\ell)=\sqrt2 a(1+e^{-i\ell})/(a^2-\ell^2)`$. In the $`|\ell|`$ form, partial fractions reduce the off-diagonal integral to differences of $`\int_0^R \ell(1+\cos\ell)/(a^2-\ell^2)\,d\ell`$. The finite part after adding $`\log R`$ is $`\log a+\cos a\,\mathrm{Ci}(a)+\sin a\,\mathrm{Si}(a)`$, by shifting the two simple denominators. For the diagonal differentiate this expression before setting $`a=j\pi`$, multiplying by $`-1/(2a)`$. The double zero of $`1+\cos\ell`$ makes the resulting integral ordinary there. Product-to-sum gives $`V`$ directly.

The sine spaces are dense in $`H^1_0`$. Preconditioning by $`L^{-1/2}`$ on both sides gives identity plus compact terms, since $`BL^{-1/2}`$ is bounded and $`L^{-1/2}`$ is compact. Thus the compressed compact parts converge in norm locally uniformly in $`z`$, giving convergence of isolated simple roots by contour projection. The script also checks the matrix elements independently with $`A g=R\mathcal H (Eg)'`$ and direct quadrature of $`V`$.

| Treatment of ordered slip | 8 symmetric modes, $`zW/c`$ | 256 symmetric modes, $`zW/c`$ |
|---|---|---|
| Ends at the strip edges | $`-0.165512+3.137845 i`$ | $`-0.165513+3.137850 i`$ |
| Fixed background | $`-0.243102+3.132508 i`$ | $`-0.243102+3.132513 i`$ |

The values are numerical approximations. The positive gap and its scaling do not rest on the table.

## 4. In what sense is this a field?

With a uniform transverse impulse and an initially unperturbed layer, the transform of the mean heading is

```math
G(z)=\frac{z}{W}\langle1,P(z)^{-1}1\rangle
     =\frac{W^2}{12c^2}z+O(z^2).
```

Indeed $`(c^2L)^{-1}1=y(W-y)/(2c^2)`$. An unconfined uniform aligning torque $`-h\theta`$ would give $`G_{\rm bulk}(z)=1/(z+h)`$ at zero wave number. In the strip such a torque adds $`hz`$ to $`P`$, with dimensionless parameter $`hW/c`$. Confinement affects both restoring and damping terms and couples the mean to other transverse profiles. The analogy with a mass as a cutoff in [the reflecting-wall dry-flock study, Eq. (42)](https://arxiv.org/pdf/2405.05148) works at the level of matching time scales, not as an additive replacement in the full retarded susceptibility. This test concerns linear dynamics. I have not assumed an equilibrium fluctuation-response identity for active noise.

The vanishing DC value is a property of (1) with the first-order normal current. Particle diffusion, if kept, also enters the wall current and can change this value. The comparison at $`|z|\sim c/W`$ involves the leading equations, where both the derivative coupling to density and Stokes dissipation have one spatial derivative. Microscopic diffusion has two. A wall which confines the liquid laterally as well would require a new stress calculation.

## 5. Qualification about a finite-inertia bath

A semi-infinite incompressible liquid need not respond instantaneously. As a check on how far the prediction can be extended, retain $`\partial_t`$ in the linear bulk fluid equation with kinematic viscosity $`\nu_f`$, keeping the same leading slip and torque law at $`k=0`$. This is an unsteady Stokes example. The transverse and normal velocities then decouple from the streamwise component, and the base drag is steady. At positive Laplace frequency $`z`$ the two stream-function factors are $`e^{-|\ell|Z}`$ and $`e^{-\sqrt{\ell^2+z/\nu_f} Z}`$. Subtract them to impose zero normal velocity and use the derivative to prescribe tangential velocity. The ratio of minus the second derivative to the first at zero is $`|\ell|+\sqrt{\ell^2+z/\nu_f}`$. Thus $`B`$ in the pencil becomes $`B+D_z`$, where

```math
D_z=R\big(\sqrt{D_y^2+z/\nu_f}-|D_y|\big)E .
```

There is a branch point even in the observable that sees the slow pair. Put $`w=(c^2L)^{-1}1`$ and extend it by zero. For $`z\downarrow0`$,

```math
\langle w,D_z w\rangle=
 \frac{|\int w|^2}{4\pi\nu_f}\,z\log\frac{\nu_f}{z W^2}+O(z).
```

To see this, integrate the multiplier against $`|\widehat w(\ell)|^2\,d\ell/(2\pi)`$. Split at $`\sqrt{z/\nu_f}`$ and $`1/W`$. Only the middle range gives a logarithm, from $`z/(2\nu_f|\ell|)`$ times the zero-frequency spectral weight. The Taylor remainder there is bounded by a constant times $`(z/\nu_f)^2/|\ell|^3`$, whose integral is $`O(z)`$ at fixed parameters. The inner range uses the uniform multiplier bound $`\sqrt{z/\nu_f}`$.

Both inverse pencils applied to $`1`$ equal $`w+O(z)`$ in $`L^2`$ by (2) and the same multiplier bound. The resolvent identity therefore gives

```math
G_{\rm unsteady}(z)-G(z)
 =-\frac{\gamma|\int w|^2}{4\pi\nu_f W}
 z^3\log\frac{\nu_f}{z W^2}+O(z^3).
```

A strictly exponentially decaying impulse response would have a transform analytic at zero. This example excludes that stronger conclusion for a finite-inertia bath. The extreme Stokes approximation on the main wave scale requires $`cW/\nu_f\ll1`$ for fixed damping ratio. Thus the $`1/W`$ gapped rate is a prediction in the regime of the cited interface equations, with no inference of a universal exponential extending to arbitrarily late times in every liquid.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
