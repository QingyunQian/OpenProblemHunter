# A square-torus counterexample

**No.** Use the permitted fixed modulus $\tau=i$, with $E=\mathbb C/(\mathbb Z+i\mathbb Z)$, $T=(1+i)/2$ and $D=D_i$. The identity is
$$
 \boxed{\,2D(z)+2D(z+T)-D((1+i)z)+D((-1+i)z)=0\,}. \tag{1}
$$
The parameter curve is $E$ itself. All four arguments are algebraic maps: multiplication by $i$ preserves the square lattice and induces an algebraic automorphism of the elliptic curve, and addition and translation are algebraic. For instance $i$ acts in the square Weierstrass model by $(X,Y)\mapsto(-X,iY)$. One may also use that a holomorphic map of compact Riemann surfaces is algebraic in their projective models.

## 1. Verification of the identity

Write $z=x+iy$. For the ordinary Bloch–Wigner function at $\exp(2\pi i(x+it))$ the sine series is
$$
 \sum_{m>0} \sin(2\pi m x)\,
 \frac{1+2\pi m |t|}{m^2}e^{-2\pi m |t|}.
$$
For $t>0$ this follows by expanding $\Im\operatorname{Li}_2(w)+\log|w|\arg(1-w)$ at $w=e^{2\pi i(x+it)}$. For $t<0$ use inversion and for $t=0$ continuity. Periodize in $t$ as in the definition of $D$. The absolute sum is uniformly bounded for $0\le y\le1$ by the summable $m^{-2}$ envelope for the nearest translates and exponential bounds for the others. The Fourier transform of the even coefficient at integer $n$ is
$$
 \frac{2}{m^2}\int_0^\infty (1+2\pi m t)e^{-2\pi m t}\cos(2\pi n t)\,dt
       =\frac{2m}{\pi(m^2+n^2)^2}.
$$
Thus in the complex exponential basis $e^{2\pi i(mx+ny)}$ the coefficient at a nonzero lattice vector is
$$
                 \widehat D(m,n)=\frac{m}{\pi i(m^2+n^2)^2},
$$
with zero constant. These coefficients are absolutely summable.

Multiplication of the argument by $1+i$ sends frequency $(u,v)$ to $(m,n)=(u+v,v-u)$. This is a bijection onto the same-parity sublattice. Multiplication by $-1+i$ has the same frequency image and sends $(-v,u)$ to that same $(m,n)$. Thus at this frequency
$$
 \widehat{D((1+i)\,\cdot)-D((-1+i)\,\cdot)}(m,n)
 =\frac{u+v}{\pi i(u^2+v^2)^2}=4\widehat D(m,n).
$$
Both terms vanish off the sublattice. Translation by $T$ multiplies coefficients by $(-1)^{m+n}$, so this agrees exactly with $2(D(z)+D(z+T))$, including the constant. This proves (1) everywhere.

## 2. The obstruction on algebraic families

Let $[P]$ denote a formal point. For any fixed $z_0$ form
$$
 R(z)=2[z]+2[z+T]-[(1+i)z]+[(-1+i)z],\qquad R(z)-R(z_0).
$$
On a common parameter curve send a formal point to the cubic differential
$$
                     [P]\longmapsto (P^*dz)^{\otimes 3}, \tag{2}
$$
extended linearly on formal sums. Here $dz$ is the invariant differential on the target $E$. This is a tensor cube, so it does not vanish as a wedge would. Any finitely many algebraic branches used to derive a relation can first be made single-valued on a common finite cover of an open set. Pullback of a nonzero cubic differential to that cover is nonzero.

Write $p=P^*dz$. Group addition of maps adds their differentials. Inversion gives zero under (2) since the power is odd. A point of order dividing two is locally constant, so the duplication difference maps to $(2p)^3-2\cdot4p^3=0$. For a principal divisor $\sum m_j[A_j]$ one has $\sum m_j=0$ and $\sum m_j A_j=0$ in $E$ by the degree and Abel conditions. Hence $\sum m_j a_j=0$ for $a_j=A_j^*dz$. The same holds for the divisor of $1-f$, with weights $n_k$ and differentials $b_k$. On a common coordinate patch
$$
                     \sum_{j,k}m_j n_k(a_j-b_k)^3=0,
$$
because every term factors with a zero degree sum or a zero first moment. This holds even when the function $f$ varies with the parameter. All three generator families are annihilated. So are all constant symbols, including every term at the basepoint.

But the image of the proposed difference is
$$
   \big(4-(1+i)^3+(-1+i)^3\big)\,dz^{\otimes3}
             =8\,dz^{\otimes3}\ne0.
$$
No nonzero multiple can therefore lie in the generated subgroup.

## 3. An obstruction even to pointwise generation

For completeness one can test directly in $\mathbb Z[E(\mathbb C)]$ at a generic specialization, without requiring that a derivation be uniform in the parameter. Let $V=E(\mathbb C)\otimes_{\mathbb Z}\mathbb Q$. Choose $z$ with images of $z,iz$ independent modulo the span of $z_0,iz_0$. Such a choice exists: any failed independence imposes a nonzero Gaussian-integer multiple of $z$ equal to a specified integer combination of the basepoint images up to torsion, and the union of these exceptional sets is countable. There is a $\mathbb Q$-linear functional $L$ on $V$ with values $1,0,0,0$ on $z,iz,z_0,iz_0$, respectively. Now $[P]\mapsto L(P)^3$ annihilates all three families by exactly the degree and first-moment argument above. On $R(z)-R(z_0)$ its value is $4-1+(-1)^3=2$. This also detects every nonzero multiple.

## Scope and antecedents

The question allows special complex tori and asks about the scalar function $D_\tau$ and the three specified families. The example uses an extra endomorphism of the square torus. It does not decide generation for a generic modulus, nor the arithmetic regulator conjecture restricted to specially admissible divisors. The latter distinction matters in [Zagier and Gangl, §8](https://people.mpim-bonn.mpg.de/zagier/files/mpim/00-9/fulltext.pdf). For the functional-equation context see [the elliptic polylogarithm discussion](https://arxiv.org/pdf/1906.11857) and [the Snowmass white paper, §4.2](https://arxiv.org/pdf/2203.07088). The obstruction allows the entire Bloch family, independently of [its degree-three reduction](https://arxiv.org/pdf/1906.05068).

The [script](verify.py) checks coefficients by rational arithmetic, independently evaluates the periodized sine series and checks the cubic obstruction. The non-generation proof is analytic and algebraic.
