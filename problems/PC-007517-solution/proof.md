# An abelian quotient at infinity for the symplectic plane

**Theorem.** For the full group $`G=\mathrm{Diff}(\mathbb R^2,dx\wedge dy)`$ there is a surjective group homomorphism

```math
G\longrightarrow \mathbb R^{\mathbb N_{\ge1}}/\mathcal B,\qquad
\mathcal B=\{x:\sup_{n\ge1}|x_n|/n<\infty\}
```

with the target written additively. It kills compactly supported elements. In particular the answer to PC-7517 is **no**.

The point is to keep track of the additive constants of Lagrangian actions. Their error under composition can be bounded using only the distance in momentum to the *lower* end of a half-cylinder. The upper extent of each image is unrestricted.

## 1. A one-sided spectral estimate

On $`T^*(\mathbb R/\mathbb Z)`$ write $`\lambda=p\,dq`$, $`O`$ for the zero section with primitive zero, and $`R_s(q,p)=(q+s,p)`$. Work with embedded circles Hamiltonian isotopic to $`O`$ and equipped with a primitive $`a`$ of $`\lambda`$ on the circle. The lift of a rotation transports the primitive unchanged.

Here are the spectral results used below, with conventions specified to fix the sign. Take coefficients in $`\mathbb F_2`$. For two such marked circles $`L,K`$, use the generating-function spectral numbers $`c_+(L,K),c_-(L,K)`$ for the top and unit cohomology classes of the base, respectively, for the **difference** of the generating functions in the indicated order. The action at an intersection is $`a_L-a_K`$. Put $`\gamma(L,K)=c_+(L,K)-c_-(L,K)`$. We use

```math
\begin{aligned}
c_\pm((L,a+b),(L,a))&=b,\\
c_+(L,K)&=-c_-(K,L),\\
c_+(L,J)&\le c_+(L,K)+c_+(K,J).
\end{aligned}
```

The pair numbers are invariant under simultaneous Hamiltonian transport with primitives. A common added constant has no effect. In particular $`\gamma`$ forgets the markings. See Viterbo's [lecture notes](https://www.imo.universite-paris-saclay.fr/~claude.viterbo/Cours-M2-2021/Quanti-chapters.pdf), Chapters 6–7, in particular Proposition 6.2 (apply it to the difference), Theorem 7.9 and Propositions 7.10–7.11. These results include the case of nontransverse intersections.

The second input is the inequality at the end of the proof of Theorem 6.3 of Viterbo, [Inverse reduction inequalities for spectral numbers and applications](https://arxiv.org/pdf/2203.13172), pp. 17–19. For the circle it gives

```math
\gamma(L,O)\le 3\sup_{s\in\mathbb R/\mathbb Z}\gamma(R_sL,L).
\tag{1}
```

Indeed the parameter manifold is the circle acting by translations, the cotangent lifts are exactly $`R_s`$, and evaluation at any base point has degree one. The circles used here lie in the Hamiltonian orbit of the zero section, where one uses the usual Lagrangian spectral metric.

**Lemma.** If $`L\subset\{p\ge -t\}`$, $`t>0`$, then $`\gamma(L,O)\le 3t`$.

*Proof.* Choose a generating function quadratic at infinity $`S(q,u)`$ for $`L`$. Its induced primitive can be used on both copies. Consider

```math
D_s(q,u,v)=S(q-s,u)-S(q,v),\qquad 0\le s\le1 .
```

Write $`c_\pm(s)=c_\pm(R_sL,L)`$. For either sign we claim

```math
c_\pm(b)-c_\pm(a)\le t(b-a),\qquad 0\le a\le b\le1.
\tag{2}
```

At any critical point in $`(q,u,v)`$ the two fiber derivatives vanish and the two base derivatives agree. Their common value is a momentum of $`L`$. Thus $`\partial_s D_s=-p\le t`$ there. For clarity we give the minmax comparison that passes this inequality to the selectors. It requires no genericity.

One may first make the difference equal to $`Q(u)-Q(v)`$ off a fixed large ball in the fiber, where $`Q`$ is the quadratic part of $`S`$. Indeed cut off the bounded remainder with a radial cutoff at radius $`M`$ to $`2M`$. Its derivatives in the fiber are uniformly bounded, whereas the fiber gradient of the quadratic part has norm at least a positive constant times $`|(u,v)|`$. There are no critical points in the changed region throughout linear interpolation, uniformly in $`s`$. This is the usual quadratic-at-infinity replacement. Equivalently, the interpolation is trivialized there by the vector field equal to minus the interpolation derivative times the fiber gradient divided by its squared norm, extended by zero inside. This bounded, fiber-preserving isotopy preserves the sublevel-pair identification (and the two Thom classes over $`\mathbb F_2`$). We keep the notation $`D_s`$.

For $`\epsilon>0`$ the locus $`\partial_s D_s\ge t+\epsilon`$ is compact in the parameter and space variables and disjoint from the space-critical locus. A smooth cutoff $`\chi`$ equal to one there can be supported in a compact neighborhood disjoint from the latter. With $`C`$ large enough the compactly supported time-dependent field $`Y_s=-C\chi\nabla D_s`$ in the space variables satisfies

```math
\partial_sD_s+dD_s(Y_s)\le t+\epsilon
```

everywhere. Its flow from $`a`$ to $`b`$ pulls $`D_b`$ back to a function at most $`D_a+(t+\epsilon)(b-a)`$. The minmax levels are unchanged by this pullback, since the isotopy fixes the deep and high ends of the sublevel pair, and are monotone under pointwise comparison by sublevel inclusion. Let $`\epsilon`$ decrease to zero. This proves (2).

The marked family closes with $`D_1=D_0`$, and both selectors are zero at both ends. Applying (2) on the two complementary intervals gives

```math
-(1-s)t\le c_\pm(s)\le st.
```

Hence $`\gamma(R_sL,L)\le t`$, and (1) proves the lemma. $`\square`$

## 2. Normalization on the lower end

Let $`H`$ be the subgroup of $`G`$ of maps which are the identity on some neighborhood of the origin. In polar area coordinates

```math
r=\pi(x^2+y^2),\qquad q=\arg(x+iy)/(2\pi)\pmod1
```

the area form is $`dr\wedge dq`$. For each integer $`n\ge1`$ identify the punctured plane with $`p>-n`$ by $`p=r-n`$. Extend $`f\in H`$ by the identity for $`p\le -n`$ to a smooth symplectomorphism $`F=F_{f,n}`$ of the full cylinder. This respects products. Define $`A_F`$ by

```math
dA_F=F^*\lambda-\lambda,\qquad A_F=0\quad\text{on the lower tail}.
```

The closed form on the right vanishes on a generating loop there and so is exact. With products read as composition we have $`A_{FE}=A_E+A_F\circ E`$ by the normalization. Thus

```math
F\cdot(L,a)=(FL,(a+A_F|_L)\circ F^{-1})
```

is a genuine action.

Here is why no support issue arises in using Section 1. On a neighborhood of any given compact connected band in the cylinder, $`F`$ agrees with a compactly supported Hamiltonian diffeomorphism. To see this, put $`T_s(q,p)=(q,p+s)`$ and consider $`F_s=T_sFT_{-s}`$ with $`s`$ decreasing from a sufficiently large $`M`$ to zero. The first map fixes a neighborhood of the band pointwise. All maps fix a common lower tail. The time-dependent symplectic velocity therefore has exact contraction with $`d\lambda`$, by the same loop test as above. Choose its Hamiltonian smoothly by normalization on that tail. Cut it off outside a compact neighborhood of the trace of a slightly enlarged band. Uniqueness of trajectories gives the assertion. In particular $`F`$ preserves the Hamiltonian orbit of $`O`$. For two circles take a single band containing both in its interior. The Hamiltonian transport primitive and $`A_F`$ differ by a *single* constant on the band, since their differentials agree. Consequently

```math
c_\pm(F\cdot L,F\cdot K)=c_\pm(L,K).
\tag{3}
```

In contrast, when transporting just one circle we always use the specified lower-end normalization.

## 3. Defect and descent

Define $`Q_n(f)=c_+(F_{f,n}\cdot O,O)`$. The triangle inequality with intermediate circle $`F_{f,n}\cdot O`$ and (3) give

```math
Q_n(fg)\le Q_n(f)+Q_n(g).
```

Duality and (3) give $`Q_n(g^{-1})=-c_-(F_{g,n}\cdot O,O)`$. The circle $`F_{g,n}O`$ lies above $`-n`$. By the lemma,

```math
0\le Q_n(g)+Q_n(g^{-1})\le 3n .
```

Applying subadditivity to $`(fg)g^{-1}`$ proves

```math
Q_n(f)+Q_n(g)-3n\le Q_n(fg)\le Q_n(f)+Q_n(g).
```

Thus the class of $`(Q_n(f))_{n\ge1}`$ is an additive homomorphism on $`H`$ with values in the stated quotient.

Let $`G_c`$ denote the normal subgroup of compactly supported plane maps in $`G`$. For $`f\in H\cap G_c`$, define primitives $`a,b`$ on the punctured plane, zero near the origin, by

```math
da=f^*(r\,dq)-r\,dq,\qquad db=f^*dq-dq.
```

Again the loop test applies. Both are constant for all large $`r`$, say $`\alpha,\beta`$. In the punctured-plane coordinates $`A_F=a-nb`$. For sufficiently large $`n`$, the zero section is fixed pointwise, with new marking $`\alpha-n\beta`$. Thus $`Q_n(f)=\alpha-n\beta`$ eventually and the homomorphism kills $`H\cap G_c`$. This accounts also for angular winding between the ends.

Finally $`G=G_c H`$. Given $`g\in G`$, first left-compose with a compactly supported Hamiltonian translation along a segment taking $`g(0)`$ to $`0`$ (cut off the linear Hamiltonian near the outside of a tube). The resulting inverse germ $`\psi`$ fixes zero. It is joined to its derivative by the area-preserving germs $`z\mapsto s^{-1}\psi(sz)`$, smoothly extended at $`s=0`$, and the derivative is joined to the identity in $`\mathrm{SL}(2,\mathbb R)`$ by polar decomposition. After smoothing the time concatenation these germs give an isotopy on a common small neighborhood. Its velocity is Hamiltonian on a small disk, since the disk is simply connected. Cutting off there realizes the germ by a compactly supported Hamiltonian map, shrinking the initial neighborhood to keep its trace inside the unchanged part. Left-composing by this realization puts the original map, after both corrections, in $`H`$. We can consequently use

```math
G/G_c\simeq H/(H\cap G_c)
```

to obtain the asserted homomorphism on all of $`G`$.

## 4. Range

Let $`\theta`$ be smooth on the positive half-line, vanishing near zero, and take

```math
f(q,r)=(q+\theta(r),r).
```

This is a smooth plane diffeomorphism with inverse given by $`-\theta`$ and it preserves area. The zero section is preserved as a set at every $`n`$, and $`dA_F=(r-n)\theta'(r)\,dr`$. Therefore

```math
Q_n(f)=\int_0^n(r-n)\theta'(r)\,dr=-\int_0^n\theta(r)\,dr.
```

For any real sequence $`x_1,x_2,\ldots`$, set $`x_0=0`$. Fix a smooth unit-integral bump supported compactly in $`(0,1)`$, and on $`(k-1,k)`$ take its translate times $`x_{k-1}-x_k`$, extending by zero at the endpoints. The sum is locally finite and $`Q_n(f)=x_n`$. This proves surjectivity. In particular $`x_n=n^2`$ gives an explicit map outside the commutator subgroup, since a finite product of commutators maps to zero. $`\square`$

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
