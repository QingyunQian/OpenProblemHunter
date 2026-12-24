# Null-energy rigidity with any number of compact internal directions

Let $`S=e^{2f}`$ and use the curvature sign in which round spheres have positive Ricci curvature. Einstein's equation implies $`\operatorname{Ric}(k,k)\ge0`$ for null $`k`$, including with a cosmological constant. The only energy inequality needed below is one radial null contraction in a specially chosen slicing. No restriction on the matter model is imposed.

**Conclusion.** For a continuous global scale symmetry in the stated compactification, the metric has a warped $`\mathrm{AdS}_{n+1}`$ factor. In particular additional special conformal Killing fields exist for every $`n\ge2`$. The original lift of dilations may contain a commuting internal isometry. I address that distinction explicitly at the end.

## 1. Global slice and a linear choice of gauge

Choose the sign so that the dilating Killing field has boundary part $`-x^a\partial_a`$. The mixed Killing equation then makes its base part $`V`$ independent of $`x`$. The other equations say $`\mathcal L_V h=0`$, $`Vf=1`$. With the global one-parameter action, flow from $`\Sigma=\{f=0\}`$ supplies coordinates $`\mathbb R\times\Sigma`$ and $`V=\partial_f`$. In the cylinder compactification the section is compact even if the original radial direction was not adapted to the scale flow. Indeed $`\mathbb R\times K`$ with $`K`$ connected closed has two ends, whereas $`\mathbb R\times\Sigma`$ for a connected noncompact $`\Sigma`$ has one. To see the latter, exhaust by $`[-j,j]\times C_j`$ with $`C_j`$ compact and proper. The upper and lower slabs join through any point outside $`C_j`$, and every point of the complement connects to them. Work componentwise if necessary. Equivalently the proof starts with a compact transverse quotient of the dilation flow.

In these coordinates write

```math
h=\lambda^2(df+A)^2+g_0 .
```

Here $`\lambda>0`$, $`A`$ a one-form, and $`g_0`$ a metric on $`\Sigma`$. No assumption of exactness or closedness of $`A`$ is made. Change to $`r=f-F(y)`$ and write

```math
h=L^2 dr^2+g_{ij}(dy^i+v^i dr)(dy^j+v^j dr).
```

All coefficients are independent of $`r`$. For $`B=A+dF`$ and $`J=\sqrt{1+\lambda^2|B|_{g_0}^2}`$ we have

```math
g=g_0+\lambda^2 B\otimes B,\quad L=\lambda/J,\quad
 v=\lambda^2 B^{\sharp_0}/J^2,\quad d\mu_g=J\,d\mu_0 .
```

The useful condition on the shift is

```math
\operatorname{div}_g(e^{nF}v/L)=0. \tag{1}
```

In fact this is **linear** in a new positive unknown $`\rho=\lambda e^{nF}`$. By the volume formula it is equivalent to

```math
\operatorname{div}_{g_0}\big(\nabla_0\rho+
 \rho(n A-d\log\lambda)^{\sharp_0}\big)=0.
```

A smooth strictly positive solution exists by the compact divergence lemma (Lemma 2.2 of *Intrinsic rigidity of extremal horizons*). In brief, the negative of this divergence operator has a positive principal eigenfunction by compact elliptic theory, and integration forces its eigenvalue to be zero. On a nonorientable section one can work on the orientation double cover and average the positive solutions under the deck group. Taking $`F=n^{-1}\log(\rho/\lambda)`$ fixes (1). This step is what allows a general non-diagonal compactification.

## 2. The weighted null identity

From now on derivatives without subscripts on the slice refer to $`g`$. Define the unit normal, second fundamental form, its trace and the normal warp derivative by

```math
\nu=L^{-1}(\partial_r-v),\quad
 K=-\frac{1}{2L}\mathcal L_v g,\quad
 \theta=\operatorname{tr}_g K=-\operatorname{div}_g v/L,\quad
 u=\nu f=(1-vF)/L .
```

The sign of $`K`$ corresponds to $`K(X,Y)=h(\nabla^h_X\nu,Y)`$. Put

```math
q=\log L-F,\quad p=\frac n{n-1},\quad w=e^{nF-pq},
 \qquad H=\theta+(n-1)u .
```

From (1) we obtain the two relations

```math
L\theta=(n-1)vF-vq,\qquad
 \operatorname{div}_g(wv)=wL\theta/(n-1). \tag{2}
```

For example the first follows by expanding $`\operatorname{div}v+v(nF-\log L)=0`$, and substitution gives the second.

Choose $`k=e^{-f}\partial_{x^0}+\nu`$. I claim the pointwise formula

```math
w L\operatorname{Ric}(k,k)=
 \operatorname{div}_g\!\big(wHv-wL\nabla q\big)
 -wL\left(|K|_g^2+\frac{\theta^2}{n-1}
                    +p|\nabla q|_g^2\right). \tag{3}
```

Here is a derivation, including the lapse terms. The warped metric formula gives

```math
\operatorname{Ric}(k,k)=\operatorname{Ric}_h(\nu,\nu)
 -n\operatorname{Hess}_h f(\nu,\nu)+\Delta_h f+n|\nabla f|_g^2.
```

Indeed the fiber contributes $`\Delta_h f+n|df|_h^2`$, and the base subtracts $`n u^2`$ as well as the Hessian. In the Riemannian radial splitting the acceleration of $`\nu`$ is $`-\nabla\log L`$. Therefore

```math
\begin{aligned}
 \operatorname{Ric}_h(\nu,\nu)&=-\nu\theta-|K|^2-\Delta L/L,\\
 \operatorname{Hess}_h f(\nu,\nu)&=\nu u+\langle\nabla\log L,\nabla F\rangle,\\
 \Delta_h f&=\operatorname{Hess}_h f(\nu,\nu)+\theta u+\Delta F .
\end{aligned}
```

For the first line, commuting divergence with the normal derivative gives $`-\nu\theta-\operatorname{tr}((\nabla^h\nu)^2)+\operatorname{div}_h(\nabla^h_\nu\nu)`$. The trace is $`|K|^2`$, while the last term is $`-\Delta\log L-|\nabla\log L|^2`$. The other two lines follow by resolving the Hessian on the normal and tangential frames.

Combining, and using $`\nu H=-v(H)/L`$, gives

```math
L\operatorname{Ric}(k,k)
 =v(H)+L\theta u-L|K|^2
 -e^{-nF}\operatorname{div}_g(e^{nF}L\nabla q).
```

To see the identity, multiply the last display by $`w`$. Integrating the transport term by parts pointwise leaves $`-H\operatorname{div}(wv)`$, which together with $`wL\theta u`$ gives $`-wL\theta^2/(n-1)`$ by (2). The transverse divergence contributes $`-\operatorname{div}(wL\nabla q)-pwL|\nabla q|^2`$. This proves (3).

## 3. Rigidity and the special conformal fields

Integrate (3) on the compact section with the Riemannian volume density. There is no boundary term. The left side is nonnegative and the remainder on the right nonpositive. Positivity of $`w,L`$ and smoothness imply everywhere

```math
K=0,\qquad q=\log C\ \text{constant},\qquad vF=0 .
```

The last assertion uses (2) and $`n>1`$. Thus $`v`$ is Killing on $`(\Sigma,g)`$ and preserves $`F`$. It is complete by compactness. Replace $`y`$ by the time $`-r`$ flow of $`v`$ applied to a new internal coordinate. This removes the shift globally and gives

```math
ds^2=g+e^{2F}\big(C^2dr^2+e^{2r}\eta_{ab}dx^a dx^b\big)
     =g+e^{2F}\frac{C^2}{z^2}(dz^2+\eta_{ab}dx^a dx^b),\quad z=C e^{-r}.
```

In particular, writing $`D=x^a\partial_a+z\partial_z`$, the fields

```math
2x_aD-(x^2+z^2)\partial_a
```

are Killing and furnish the special conformal transformations. They have no internal component and preserve the warp factor. The statement is about Killing fields on the Poincaré patch, as distinct from completeness of every special conformal flow on that patch.

## Which lift of a dilation?

The given dilation in these last coordinates is $`-D+v`$, so the metric also admits $`-D`$ independently. The enhancement of **boundary** scale symmetry follows. If one insists that *any preselected lift itself* occur in the conformal brackets with the prescribed translations, that stronger claim is false even on a product. Take $`\mathrm{AdS}_{n+1}\times T^m`$ with flat torus and lift $`-D`$ by adding a nonzero torus translation. Null Ricci is $`n/C^2`$ times the squared torus component, hence nonnegative. The two Ricci eigenspaces are distinct, so a Killing flow preserves the two factor distributions. In particular its internal component is independent of the AdS coordinates. Its brackets with boundary translations cannot produce the torus translation in the dilation. The example has full conformal symmetry and is no counterexample to the geometric enhancement question.

## Independent identity check

The code uses a two-dimensional compact-direction chart, a nonconstant unit-determinant metric and a divergence-free weighted shift. It computes $`\operatorname{Ric}_h`$ directly from Christoffel symbols, with exact rational evaluations at a point, and compares (3) in several boundary dimensions. The local test data need not obey the null energy condition. They test the identity before any inequality is imposed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
