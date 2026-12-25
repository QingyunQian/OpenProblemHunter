# The mixed framid stress as a single radial derivative

Use the conventions of Section 5.2 of [the posing paper](https://arxiv.org/abs/2101.11620), in particular its stress insertion (83), residue definition (84) and longitudinal kinetic matrix (85). Write $`k=|\mathbf k|`$, $`c=c_L`$, $`a=b_1`$, $`b=b_2`$, and take the scalar speed to be one as in that calculation. The claim is about the **sum** of the two positive-frequency contributions, at one loop but without expanding in either mixing. With $`\omega_\pm`$ the two mode frequencies and $`S=\omega_++\omega_-`$, the combined integrand of $`\rho+p`$ with measure $`d^d k/(2\pi)^d`$ is


```math
\boxed{\frac{1}{2d}\,(d+k\partial_k)S(k)
       =\frac{1}{2d}\,\nabla_{\mathbf k}\cdot(\mathbf k S(k)).} \tag{1}
```


The transverse free Goldstones can be added by adding their frequencies to $`S`$. They have no mixing here. The right hand side is generally **nonzero** at fixed momentum. Its integral is zero in spatial dimensional regularization, including the massive terms. This explains the cancellation without evaluating any of the separate special-function integrals.

## 1. Off-shell identity

Write $`X=\omega^2-c^2k^2`$, $`Y=\omega^2-k^2-m^2`$. The inverse-propagator matrix and determinant are


```math
K=\begin{pmatrix}X&-k(b\omega+i a)\\-k(b\omega-i a)&Y\end{pmatrix},\qquad
 P=XY-k^2(a^2+b^2\omega^2).
```


For a simple positive root $`u`$ the residue is $`\operatorname{adj}K(u,k)/P_\omega(u,k)`$. Form the stress numerator **before** taking the residue. Including the factor $`d`$ multiplying $`\rho+p`$, the source insertion gives


```math
J=(d+1)\omega^2Y+[(d+1)\omega^2-m^2]X
    +(i a-(d+1)b\omega)(b\omega+i a)k^2 .
```


Here the last product uses the upper-right adjugate entry, so no assumption of real off-diagonal residues is required. Direct polynomial differentiation gives


```math
\boxed{ J=\tfrac12(d\omega P_\omega-kP_k)+2P-i d\,a b\,\omega k^2.} \tag{2}
```


For example $`\tfrac12\omega P_\omega=\omega^2(X+Y-b^2k^2)`$ and $`-\tfrac12 kP_k=k^2(c^2Y+X+a^2+b^2\omega^2)`$. The two surplus factors of $`XY`$ then complete $`2P`$. Thus most of the stress insertion is a frequency and momentum dilation derivative of the *same determinant that fixes the poles*.

## 2. Residue sum

At a root $`P=0`$ and $`-P_k/P_\omega=u'(k)`$. The remaining imaginary term cancels locally in $`k`$:


```math
\sum_{u=\omega_\pm}\frac{u}{P_\omega(u,k)}
 =\frac1{2(\omega_+^2-\omega_-^2)}
  +\frac1{2(\omega_-^2-\omega_+^2)}=0.
```


This uses the monic even factorization of $`P`$. Equivalently a Hermitian symmetrization removes this term when taking the real part. Dividing (2) by $`dP_\omega`$ at the two poles and summing proves (1).

Take $`m,c>0`$, real mixings and $`a^2<c^2m^2`$, which suffice for stable positive frequencies for $`k>0`$. Indeed their squared sum in the sense $`\omega_+^2+\omega_-^2`$ is $`m^2+(1+c^2+b^2)k^2`$, the product of the squares is $`k^2[c^2(k^2+m^2)-a^2]>0`$, and the discriminant is the nonnegative free discriminant plus nonnegative terms. The sum itself has the regular expression


```math
S(k)=\sqrt{m^2+(1+c^2+b^2)k^2+2k\sqrt{c^2(k^2+m^2)-a^2}} .
```


Possible free-mode crossings are handled directly by the decoupled modes or by continuity of this expression. There is no need to assume $`c<1`$ in the summed formula.

## 3. The regulator matters

A hard cutoff applied just to (1) would leave a surface term. To justify the zero in the regularization of the question, let $`v_\infty=\sqrt{(1+c)^2+b^2}`$ and $`F=S-v_\infty k`$. The subtracted term and its dilation derivative are scaleless powers, zero by the dimensional-regularization convention. Now $`F=O(1)`$ at zero with bounded right derivative and $`F=O(k^{-1}),\ F'=O(k^{-2})`$ at infinity. In the nonempty strip $`0<\Re d<1`$, the remaining radial integral is proportional to


```math
\int_0^\infty k^{d-1}(d+k\partial_k)F\,dk
 =[k^d F]_0^\infty=0 .
```


The identity continues in $`d`$ by dimensional regularization (the endpoint power expansions also give meromorphic continuation by subtraction). Thus no equality of unrelated divergent integrals, or interchange of two separately ill-defined limits, is needed. It is essential to retain the same $`d`$ in the stress and integration measure.

## 4. Matching the explicit perturbation series

Set $`E=\sqrt{k^2+m^2}`$. Through total degree two in the two mixings the sum is


```math
S=ck+E+\frac{b^2k^2-a^2 k/(cE)}{2(ck+E)}
    +O((|a|+|b|)^4).
```


Consequently the entire second-order contribution is


```math
(\rho+p)^{(2)}=
 \int\frac{d^d k}{(2\pi)^d}\,
 \frac1{4d}(d+k\partial_k)
 \frac{b^2k^2-a^2 k/(cE)}{ck+E}.
```


The coefficients of $`a^2`$ and $`b^2`$ vanish separately after integration by exactly the same subtraction argument. To make contact with Table 1, rationalize using $`1/(E+ck)=(E-ck)/(m^2+(1-c^2)k^2)`$ before differentiating. This yields the denominator squared and both the even and odd powers of $`k`$ of the eight mixing rows. The supplied symbolic check independently assembles those rows and verifies equality as a rational identity modulo $`E^2-k^2-m^2=0`$. The first three rows likewise come from $`(d+k\partial_k)(ck+E)/2`$ before dividing by $`d`$.

The paper already obtains the integrated zero. The additional result here is the off-shell identity and its local-in-momentum reduction for both mixings simultaneously. It concerns this vacuum insertion, without inferring the same result for a finite-density state with a different stress insertion or for loop orders beyond the quadratic determinant.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
