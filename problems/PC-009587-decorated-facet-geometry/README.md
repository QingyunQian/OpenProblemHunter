# PC-9587 | Ordered simplex forms with a vertex transform

Here is a weighted positive-geometry solution. The geometry is universal, while masses and polarizations enter the operations on its form. The answer is a momentum integral transform, including the analytic terms. In particular the input weights do **not** contain a two-time Green function or a four-point shape.

Use $`u=-\eta>0`$, $`a=1/(Hu)`$, and the two branches $\sigma=\pm1$ of the in-in contour, with $+1$ the ket. Strip the spatial delta function. Keep a final cutoff $`u_0>0`$ until the contour sum has been made.

## 1. Form and transform

For $v$ vertices take the positive projective simplex on the time rays $`t_i=u_i-u_0\ge0`$. Triangulate its cone by the orders $`t_{\pi_1}\ge\cdots\ge t_{\pi_v}`$. For each cell use the canonical form of the **polar simplex** in energy space. Its independent facet coordinates are $`S_j=\sum_{i\le j}X_{\pi_i}`$. Suppressing the projective volume element and orienting for positive cone volume, its coefficient is

$$
C_\pi(X)=\prod_{j=1}^v S_j^{-1}.
$$

Indeed the rays are the successive partial sums of unit vectors, of determinant modulus one. Equivalently the form is the wedge of $`d\log(S_j/S_v)`$ for $`j<v`$. Thus a face residue cuts the list into two ordered lists, with energies on that face, and equals the product of their forms. For one vertex use the homogeneous coefficient $1/X$.

At two vertices the dual interval is split at $`(1,1)`$. The answers are

$$
C_{12}=\frac1{X(X+Y)},\qquad C_{21}=\frac1{Y(X+Y)},\qquad C_{12}+C_{21}=\frac1{XY}.
$$

These also arise by splitting the coefficient $`1/(ZXY)`$ of a triangle and taking the $Z=0$ residue. The split **before** applying the weights matters on the same branch.

For each term choose a single-variable profile $`f_i(t_i)`$ at every vertex. Apply

$$
\mathcal P_\pi[f_1,\ldots,f_v]=
\int\prod_i\frac{d\omega_i}{2\pi}\,\widehat f_i(\omega_i)
\ C_\pi(\delta_i+i\omega_i),\qquad
\widehat f_i(\omega)=\int_{\mathbb R}dt\, e^{i\omega t}f_i(t),\quad \delta_i>0 .
$$

Smoothly extend the profiles past $t=0$ and first use smooth large-time cutoffs. Take the BD Abel limit, or equivalently the vacuum contour, after the integrations. For a polynomial times a plane wave use $`t\mapsto-\partial_X`$ directly. The prescription is independent of the extensions. To prove it write $`1/S_j`$ as the Laplace integral on its positive ray. The ray variables are exactly the successive time differences with the last measured from the final slice. Fourier inversion gives the ordered integral of the product of profiles with damping $`\exp(-\sum\delta_i t_i)`$. This identity proves the transform for arbitrary mode functions. It is also a direct algorithm from rational forms, with no ordering functions left in the frequency integrals.

Use the following decorations.

* An external leg with positive-frequency mode $h$ contributes $`h(u_0)h^*(u)`$ on $+$ and its conjugate on $-$. A real rescaling at the observation slice is allowed.
* On a $++$ edge place $h$ at smaller $u$, $`h^*`$ at larger $u$. Conjugate this rule on $--$. On an edge joining $+$ to $-$ place $`h^*`$ at $+$ and $h$ at $-$ regardless of order. Use a common physical polarization sum at the ends. The order-independent edges permit the unsplit $`1/(XY)`$.
* Multiply at each vertex by $i\sigma$ times the polarized local action density. Spatial derivatives are momenta and time derivatives act on the attached profiles. For differentiated internal lines use the distributional derivative of the ordering as well, collapsing a coincident edge to the lower simplex with its equal-time commutator. Equivalently use canonical phase space with its Hamiltonian contacts. The tests below have no differentiated propagating internal edge.
* Sum orders, contour colors and labeled graphs once with their usual symmetry factors. For a wavefunction use only the ket, divide out final legs, and on an internal ket edge subtract the separable image $`h(u_0)h^*(u)h^*(v)/h^*(u_0)`$ to impose zero final boundary value.

These rules give the contour Wick expansion by the ray proof. For example an ordinary conformal half-line propagator, after Euclidean rotation, gives the sum of $`C_{12}(x+r,y-r)`$, $`C_{21}(x-r,y+r)`$ minus $`1/[(x+r)(y+r)]`$, all divided by $2r$. The result $`1/[(x+y)(x+r)(y+r)]`$ is the familiar [one-edge polytope](https://arxiv.org/abs/1709.02813). Shifted terms are interpreted by continuation from convergence.

## 2. Generic mass and the collider residue

In four spacetime dimensions use $`-g\sqrt{-g_{\rm metric}}\,\chi^2\sigma_m/2`$ and observe $`\chi/(Hu_0)`$ for a conformally coupled external field. Then at zero cutoff the external profiles are $`Hu\,e^{-i\sigma k u}/(2k)`$. Take

$$
h_s(u)=\frac{\sqrt\pi}{2}H e^{i\pi(\nu/2+1/4)}u^{3/2}H_\nu^{(1)}(su),
\qquad \nu^2=9/4-m^2/H^2.
$$

Use the normalized conjugate even for imaginary $\nu$. For $`12|34`$ take the two cells above, summing $\sigma,\tau$. The first input profile is

$$
\frac{-i\sigma g}{4k_1k_2 H^2}\,u^{-2} e^{-i\sigma x u}
\times\{\text{mode assigned to end 1}\},\qquad x=k_1+k_2 ,
$$

the second uses $`3,4,\tau,y=k_3+k_4`$. Add the other partitions. At nonzero cutoff use the exact external profiles of §1. This formula gives the full exchange for generic mass, including light masses with the cutoff retained if required. The test below is insensitive to terms analytic in $s^2$.

Let $\nu=i\mu$, $`\mu>0`$. In either Wightman product the coefficient of the equal powers $`(uv)^{3/2+i\mu}`$ is

$$
D_+(s)=-\frac{\pi H^2}{4\sinh^2(\pi\mu)\Gamma(1+i\mu)^2}
(s/2)^{2i\mu}.
$$

This follows from $`H_{i\mu}^{(1)}=(e^{\pi\mu}J_{i\mu}-J_{-i\mu})/\sinh\pi\mu`$. The other equal-power coefficient is its conjugate. Mixed powers have only integral powers of $s^2$. Importantly the equal powers have the **same** coefficient for both orders, so their common-face pole cancels by $`C_{12}+C_{21}=1/(XY)`$. This gives the nonanalytic residue by transforming two one-ray forms. Writing $\lambda=1/2+i\mu$,

$$
B_{12}(\lambda)=-\frac{2g\,\Gamma(\lambda)\sin(\pi\lambda/2)}
 {4k_1 k_2 H^2 x^\lambda},\qquad
\mathcal C_{\rm signal}= D_+(s)B_{12}(\lambda) B_{34}(\lambda)
+\text{c.c.}
$$

Indeed the two branch phases of the one-ray Mellin transform are $e^{\mp i\pi\lambda/2}$. The displayed leading term has oscillation $`\mu\log(s^2/(4xy))`$ up to a constant phase. For the full descendants at each end replace $`B(\lambda)`$ by

$$
\sum_{a\ge0}\frac{(-s^2/4)^a}{a!(1+i\mu)_a}B(\lambda+2a).
$$

The Bessel series can first be integrated with sufficiently large damping and continued. The resulting series converges for $`|s|<\min(x,y)`$ by the ratio test. The equal-power extraction is valid under this continuation because the order cancellation holds already for the two full equal-index Bessel products. For real nonresonant $\nu$ continue the **pair** of terms with $i\mu\to\nu$, rather than conjugating after continuation. Coalescing powers require a joint limit with analytic terms. This recovers the oscillatory test without using the signal as a weight.

## 3. Full gravitational test

Here is a finite coefficient prescription for the tensor weights to avoid a long polarization polynomial. In conformal time use the ADM density, with the Dirichlet surface term understood,

$$
L=\frac{M_{\rm Pl}^2}{2}N\sqrt\gamma
\left[{}^{(3)}R-6H^2+K_{ij}K^{ij}-K^2\right],\quad
K_{ij}=\frac{\partial_\eta\gamma_{ij}-\nabla_i N_j-\nabla_j N_i}{2N},
$$

$$
\gamma=a^2 e^h,\quad \partial_i h_{ij}=h_{ii}=0,\quad
N=a(1+n),\quad N^i=w^i .
$$

Use the spatially integrated density at each time. In $`L(\epsilon h,\epsilon^2 b)`$, $`b=(n,w)`$, keep degrees three and four. Write degree four as $`L_{40}+J(h,h)b+b A b/2`$. Use

$$
L_4=L_{40}-J A^{-1}J/2,\qquad
L_3=\frac{M_{\rm Pl}^2 a^2}{4}
(h_{ik}h_{jl}-h_{ij}h_{kl}/2)\partial_k\partial_l h_{ij}.
$$

All coefficients here require only the series for $e^{\pm h}$ through degree four, ordinary derivatives and a spatial matrix inverse. For clarity the quadratic constraint density divided by $`M_{\rm Pl}^2a^2/2`$ is

$$
-6\mathcal H^2n^2-4\mathcal H n\,\partial_i w_i+
\partial_{(i}w_{j)}\partial_{(i}w_{j)}-(\partial_iw_i)^2,\qquad
\mathcal H=a'/a .
$$

The transverse block and the lapse–longitudinal block are invertible at nonzero channel momentum. The linear TT response of $b$ vanishes, so substitution of the quadratic constraint solution suffices. The cubic follows by spatial integration by parts, with the radial cubic trace proportional to $`\operatorname{tr}(h'[h',h])=0`$. These rules retain the instantaneous contributions as well as the local four-vertex.

For unit-norm TT polarizations use $`h_k(u)=2H(1-iku)e^{iku}/(M_{\rm Pl}\sqrt{2k^3})`$ per polarization. Let $`V_j`$ be the coefficient of $`r_1\cdots r_j`$ in $`L_j(\sum r_i h_i)`$ with the indicated profiles and polarization tensors. With $\mathcal E$ denoting decorated external legs and $I,I'$ the two assigned internal profiles, the result is

$$
\sum_\sigma\mathcal P_1[i\sigma V_4(\mathcal E_1,\ldots,\mathcal E_4)]
+\sum_{ij|kl}\sum_{\sigma,\tau,\pi,\lambda_g}
\mathcal P_\pi[i\sigma V_3(\mathcal E_i,\mathcal E_j,I_{\lambda_g}),
i\tau V_3(\mathcal E_k,\mathcal E_l,I'_{\lambda_g})].
$$

The partitions are unordered, the two cells and four branch assignments are distinct, and the constraint term is included only once. Use the same cutoff on all terms before taking the late-time limit. This is a form formula for the full connected tree correlator in exponential tensor variables. It can be evaluated with polynomial derivatives and integrations for inverse powers of $u$. On a cut the ordering-independent product of the two modes glues the two one-ray transforms with

$$
\sum_{\lambda_g} e_{ij}^{\lambda_g}e_{kl}^{\lambda_g*}
=(P_{ik}P_{jl}+P_{il}P_{jk}-P_{ij}P_{kl})/2,\qquad
P_{ij}=\delta_{ij}-\hat s_i\hat s_j .
$$

The constraint inverse has no propagating time edge. Hence the factorization is into physical tensor modes only. Equality of the uncut expression with the ADM in-in result follows term by term from the cone identity and stationary elimination of $b$, including the pure contact term.

**Scope.** Compare [the direct tensor computation](https://arxiv.org/abs/1502.02329), [the massive Grassmannian construction](https://arxiv.org/abs/2605.21581), [projective numerators](https://arxiv.org/abs/2610.08915) and [the review](https://arxiv.org/abs/2609.19252). The geometric input here encodes ordered propagation and its boundary factorizations. It needs a specified one-vertex transform. No rational, undecorated canonical form by itself is claimed to carry a complex mass exponent.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
