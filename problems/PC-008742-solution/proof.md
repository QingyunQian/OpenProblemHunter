# A fourth-order dipole criterion and a lightcone with oscillating center

Write $`q=\hat\gamma`$, $`n=(f^1,f^2,f^3)`$ for the unit direction vector, $`D,\Delta`$ for the unit sphere connection and Laplacian ($`\Delta n=-2n`$), and integrate with $`d\Omega=d\hat\mu`$. Let $`h_0(r)=1-2m/r`$. All angular tensor estimates on the background spheres use $`q`$ as in Definition 2.5 of the foliation paper. The ambient curvature estimates use its Definition 2.7, with each angular argument scaled to physical size one.

## 1. A necessary and sufficient condition

On the **background** spheres put

```math
d(r,n)=\frac{r^4}{4}\left(\bar\theta_r\theta_r-\frac4{r^2}h_0(r)\right).
```

Then

```math
\boxed{\quad Z_{\rm sp}(\Sigma_\sigma)
 =-\frac{1}{8\pi m}\int n\,d(\sigma,n)\,d\Omega+O(\sigma^{-1}).\quad} \tag{1}
```

Thus precisely the three first moments of $`d`$ have to converge. For example, a limiting fourth-order coefficient in $`L^1`$ suffices. An odd part going to zero in $`L^1`$ suffices for center zero, as does a little-oh improvement of the $`O(r^{-4})`$ error in the background product. Purely radial errors can be left untouched.

Here are the estimates needed in proving (1). For the centered foliation, with true area radius $`\sigma`$, write $`\omega=\sigma+f`$. Then

```math
f=b_\sigma\cdot n+O_{C^2(q)}(\sigma^{-1}),\qquad |b_\sigma|\le C.
 \tag{2}
```

Indeed apply Proposition 3.3, (3.2)–(3.3) of the [foliation paper](https://arxiv.org/pdf/2412.17563) in its a priori class (Theorem 5.2 and proof). The area radius of $`\omega^2 q`$ is $`\rho_e=\sigma+O(\sigma^{-1})`$ since the metric error is $`O(1)`$ in $`q`$ and the area error is $`O(1)`$. The approximating function $`\rho_e/(\sqrt{1+|\alpha|^2}-\alpha\cdot n)`$ has $`|\alpha|=O(\sigma^{-1})`$ and $`C^{2,\beta}`$ error $`O(\sigma^{-1})`$. This gives (2) with $`b_\sigma=\rho_e\alpha`$. This use of centering does not assume convergence of the scaled boosts.

Take $`k=\bar L=\partial_r`$, let $`\ell`$ be the other background null normal with $`g(k,\ell)=2`$, and set $`T_A=g(\ell,\nabla_A k)`$, a signed twice torsion, hence $`O(r^{-2})`$ in $`q`$. Quantities below are first formed at fixed $`r`$ with $`\gamma_r`$ and then evaluated at $`r=\omega`$. Put $`v=\operatorname{grad}_{\gamma_r}\omega`$. The graph has basis $`X_A=\partial_A+\omega_A k`$, normals $`k`$ and $`\ell-2v-|v|^2k`$. The outgoing trace stays $`\bar\theta_r`$. Contracting minus the scalar product of the second normal with $`\nabla_{X_A}X_B`$, using $`[k,\partial_A]=0`$ and $`\nabla_k k=0`$, gives the other trace

```math
\theta_r-2\Delta_{\gamma_r}\omega-2T(v)
       +4\bar\chi_r(v,v)-\bar\theta_r |v|^2 .
```

For example the two mixed connection terms give $`-T_A\omega_B-T_B\omega_A`$ and $`2\bar\chi_{AC}v^C\omega_B+2\bar\chi_{BC}v^C\omega_A`$. The Hessian here uses the connection of the fixed background sphere.

The hypotheses give $`\bar\theta_r=2/r+O(r^{-3})`$, $`\theta_r=2h_0/r+O(r^{-3})`$, $`d=O(1)`$ and $`\partial_r d=O(r^{-1})`$ by the differentiated bounds. The fixed-radius Laplacian on $`f`$ is $`r^{-2}\Delta f+O(r^{-4})`$, $`T(v)=O(r^{-4})`$, and $`\bar\chi_r(v,v)=r^{-3}|Df|^2+O(r^{-5})`$. Thus

```math
\frac{\mathcal H^2}{4}
 =\frac{1-2m/\omega-\Delta\log\omega}{\omega^2}
      +\frac{d(\sigma,n)}{\sigma^4}+O(\sigma^{-5}).
```

Expanding gives

```math
\frac1{\sigma^2}
 +\frac{-2m-(\Delta+2)f}{\sigma^3}
 +\frac{6mf+3f^2+3f\Delta f+|Df|^2+d(\sigma,n)}{\sigma^4}
 +O(\sigma^{-5}).
```

Project on $`n`$. The left side is constant, the second-order operator kills the dipole under integration by parts, and the three quadratic terms are even up to $`O(\sigma^{-1})`$ by (2). Finally $`Z_{\rm sp}=3\int nf\,d\Omega/(4\pi)+O(\sigma^{-1})`$. This proves (1).

## 2. Exact counterexample

Let $`a(s)`$ be any bounded smooth vector with $`a^{(j)}(s)=O(s^{-j})`$ for all $`j\ge1`$. Use

```math
\omega_s(n)=\frac{s}{B-b\cdot n},\qquad
 b=\frac{a(s)}s,\qquad B=\sqrt{1+|b|^2}.
```

These graphs foliate an end since $`\omega_s=s+a(s)\cdot n+O(s^{-1})`$ and $`\partial_s\omega_s=1+O(s^{-1})`$. Denote the inverse by $`s(r,n)`$. On a spacetime exterior take

```math
g=-F\,du^2-2\,du\,dr+r^2q,\qquad
 F=1-\frac{2m r^2}{s(r,n)^3},\qquad N=\{u=0\}.
```

This construction requires no field equation. In particular the example need not be vacuum. The implicit equation and the bound away from zero on $`\partial_s\omega_s`$ give

```math
s=r-a(r)\cdot n+O(r^{-1}),\qquad
 F=h_0-\frac{6m\,a(r)\cdot n}{r^2}+O(r^{-3})
```

with symbol bounds. To see this, all $`(s\partial_s,D)`$ derivatives of $`\omega_s-s`$ are bounded. Implicit differentiation replaces $`r\partial_r`$ by $`(r/(s\partial_s\omega_s))s\partial_s`$ and $`D|_r`$ by $`D|_s-(D\omega_s/\partial_s\omega_s)\partial_s`$. This maintains the orders at every finite order, including for the Taylor remainder $`a(s)-a(r)`$.

Here $`k=\partial_r`$ is affine, $`\ell=-2\partial_u+F\partial_r`$, $`\bar\chi_r=rq`$, $`\chi_r=rFq`$, $`T=0`$. In particular one can use the radial $`h_0`$ and put the entire angular correction in the allowed $`O(r^{-1})`$ term of $`\chi_r`$. For curvature, use the common frame $`\partial_u,\partial_r,r^{-1}e_A`$ with $`e_A`$ a local $`q`$-orthonormal frame. Its commutator coefficients and the Schwarzschild connection are $`O(r^{-1})`$. The metric difference is $`O(r^{-2})`$ with each frame derivative gaining one inverse power (the coefficients are stationary). The frame Koszul formula gives a connection difference $`O(r^{-3})`$, hence curvature difference $`O(r^{-4})`$ and covariant derivative difference $`O(r^{-5})`$, with symbol bounds throughout. Switching to the respective null frames changes the Schwarzschild components by relative frame errors $`O(r^{-2})`$ and preserves the estimates. This verifies also the mixed derivatives required in the question. The leading Bondi mass aspect is $`m`$ with zero dipole.

The graph formula is now exact with $`\mathcal H^2/4=(F-\Delta\log\omega_s)/\omega_s^2`$. Directly $`(1-\Delta\log\omega_s)/\omega_s^2=(B^2-|b|^2)/s^2=1/s^2`$, so

```math
\mathcal H^2=\frac4{s^2}\left(1-\frac{2m}{s}\right).
```

These are the centered leaves. Indeed both null forms on these graphs are pure trace, since the possible trace-free Hessian combination is proportional to $`(D^2\omega_s-2D\omega_s\otimes D\omega_s/\omega_s)^\circ=-\omega_s^2(D^2(1/\omega_s))^\circ=0`$. They satisfy the fixed width, trace-free and scaled $`C^3`$ bounds of Definition 3.1 and Theorem 5.2 (see also Remark 5.3). For the area and center, integrate

```math
\int\frac{d\Omega}{(B-b\cdot n)^2}=\frac{4\pi}{B^2-|b|^2}
```

and differentiate in $`b`$ at fixed $`B`$ before imposing $`B^2-|b|^2=1`$. Thus $`\sigma=s`$ and $`Z_{\rm sp}=sb=a(s)`$ exactly. Take $`a(s)=(0,0,\sin\log s)`$.

## 3. Comparison on the common Bondi domain

The decay conditions concern one null hypersurface. They do not supply the vacuum Bondi hierarchy or an action of translations on a family of cuts. We first compare where both prescriptions have their usual joint meaning. Take a compatible smooth vacuum Bondi–Sachs expansion with outgoing radiation condition, in a rest frame adapted to $`N`$ as a constant $`u`$ cone, with the same round directions and normalization. Use $`R`$ for luminosity radius. In the conventions of [Chen–Keller–Wang–Wang–Yau, Sections 1–2](https://arxiv.org/pdf/2102.03221),

```math
g=-UV\,du^2-2U\,du\,dR+
 R^2 h_{AB}(dx^A+W^Adu)(dx^B+W^Bdu),\qquad \det h=\det q .
```

Write $`C`$ for the shear coefficient and $`N_A`$ for the angular momentum aspect. On this cone $`R=(\det\gamma_r/\det q)^{1/4}=r+O(r^{-1})`$, so the trace-free $`O(R)`$ coefficient of $`\gamma_r`$ forces $`C=0`$. From the Bondi expansions, on this cut,

```math
U=1+O(R^{-3}),\quad
 V=1-\frac{2M}R+\frac{D_A N^A}{3R^2}+O(R^{-3}),\quad
 W^A=\frac{2N^A}{3R^3}+O(R^{-4}).
```

The normalized affine generator is $`U^{-1}\partial_R`$, so $`dr/dR=U`$ and in fact $`r-R=O(R^{-2})`$, with angular derivatives. For constant $`R`$ the other normal is $`-2\partial_u+V\partial_R+2W^A\partial_A`$. The determinant condition gives the product

```math
\frac{\bar\theta\theta}{4}
 =\frac{V+R D_A W^A}{UR^2}
 =\frac1{R^2}-\frac{2M}{R^3}+\frac{D_A N^A}{R^4}+O(R^{-5}).
```

Changing to constant $`r`$ affects this expansion only at $`O(r^{-5})`$ by the small graph formula in Section 1 (apply it to $`R=\mathrm{const}`$ as a graph over the affine foliation). Thus $`M=m`$ pointwise and $`d\to D_A N^A`$. Equation (1) gives

```math
Z^i_\infty=\frac1{8\pi m}\int D^A n^i\,N_A\,d\Omega . \tag{3}
```

Both cited definitions give exactly the numerator integral in the convention omitting $`1/(8\pi)`$. In the 2021 paper the normalized shear potentials vanish, as do derivatives of $`M`$. In [Chen–Wang–Wang–Yau, Eq. (1.8)](https://arxiv.org/pdf/2107.05316) take $`Y^A=D^A n^i`$, $`Y^1=-n^i`$, $`Y^0=0`$. The $`u`$ term integrates to zero and all shear terms vanish. Thus (3) agrees with **position**, i.e. the boost charge divided by the energy in the same normalization. The unnormalized charge is $`8\pi m`$ times (3).

This relation uses real information beyond existence of the limit. For instance the constant nonzero $`a`$ version of Section 2 has no shift or shear in its displayed Bondi metric, hence no angular momentum aspect in the metric coefficient prescription, yet has center $`a`$. Its $`V`$ violates the vacuum second-order relation. Substituting such data formally into just the charge integrals gives zero. This is not a discrepancy within the vacuum comparison theorem.

## 4. Translations

For Schwarzschild in the standard frame (3) is zero. Use the passive convention $`u_{\rm old}=u_{\rm new}+f`$, with $`f=T+A\cdot n`$. For $`T=0`$ this corresponds asymptotically to $`x_{\rm new}=x_{\rm old}+A`$. In a stationary shear-free rest expansion the shift of $`N_A`$ is $`3mD_A f`$. Here is a direct sign and coefficient check. In Bondi gauge the infinitesimal pullback generator has

```math
\xi^u=f,\qquad \xi^A=-D^A f/R+O(R^{-3}),\qquad
 \xi^R=\Delta f/2+O(R^{-2}).
```

Indeed preservation of $`g_{RR},g_{RA}`$ gives $`\partial_R\xi^u=0`$, $`\partial_R\xi^A=U h^{AB}D_B f/R^2`$, with zero limiting angular shift. The determinant gives $`\xi^R=-R(D_A\xi^A+W^A D_A f)/2`$. The order $`R`$ change of the angular metric is $`R(q\Delta f-2D^2 f)=0`$. The mass stays fixed and

```math
(\mathcal L_\xi g)_{uA}
 =-(1-2m/R)D_A f-D_A(\Delta f/2)+O(R^{-2})
 =\frac{2m}{R}D_A f+O(R^{-2}).
```

Stationarity is preserved and $`g_{uA}=2N_A/(3R)+O(R^{-2})`$, so this integrates to the stated finite shift. In particular the translated Schwarzschild cuts satisfy the decay conditions. Their metric has zero shear coefficient and no $`u`$ derivatives, $`W=O(R^{-3})`$, and $`r=R+O(R^{-2})`$. Differentiating the angular metric in the two normals gives the required null forms, and $`R^2\partial_R W`$ and $`D U`$ give torsion of order $`O(R^{-2})`$. In a unit angular frame the stationary metric differs from the standard one by $`O(R^{-2})`$ with symbol estimates, so the curvature argument in Section 2 applies. Finally $`\int Dn^i\cdot Dn^j\,d\Omega=8\pi\delta_{ij}/3`$, giving

```math
Z_{\rm new}= Z_{\rm old}+A .
```

Reversing the convention reverses the sign. A finite nontrivial boost out of the rest frame gives a nonzero Bondi momentum and lies outside the centered hypotheses.

These translations compare adapted cones. Simply adding $`A\cdot n`$ to the affine radius on one fixed cone introduces an order-$`r`$ metric term and is not an allowed change of its normalized radial gauge. Nor is there a universal evolution law between translated cuts from one-cone decay alone. For example take two disjoint $`u`$ intervals with the metric of Section 2 for different constant vectors $`a_1,a_2`$, and interpolate $`F`$ smoothly between them. Both selected constant-$`u`$ cones obey the hypotheses, have the same rest mass and are related at infinity by a pure time shift of cuts, yet their positions can be prescribed independently. This illustrates why the stationary translation test and a statement about arbitrary different cuts require different hypotheses.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
