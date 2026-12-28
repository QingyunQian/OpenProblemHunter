# Many continuations and their permutations in every degree

The [quadratic example](proof.md) extends in two ways. Fix $`n\ge3`$, $`d\ge2`$ and put

```math
k=\lfloor n/2\rfloor,\qquad D=d^k.
```

There is a degree-$`d`$ polynomial automorphism with distinct marked saddles of unstable dimension $`k`$, an initial heteroclinic point and a marked path such that **every** sufficiently close admissible path from the same starting triple has at least $`D`$ continuous lifts ending at distinct heteroclinic points. At the split endpoint the $`D`$ local intersections are transverse. Loops in the same coefficient neighborhood, based at that endpoint and staying in the simple locus of these intersections, realize their full symmetric group.

The negative conclusion still concerns uniqueness as required by PC-10754. We give local lifts over the whole interval, so these examples are compatible with an existence-only conclusion. The initial point is nontransverse. We do not require paths testing the uniqueness assertion to respect a product structure.

## 1. A one-variable orbit for arbitrary degree

Choose a nontrivial $`d`$-th root of unity $`\zeta`$, take $`q^{d-1}=1-\zeta`$, set $`c=\zeta q`$ and let $`P_0(x)=x^d+c`$. The critical orbit is $`0\mapsto c\mapsto q\mapsto q`$. The multiplier $`d(1-\zeta)`$ has modulus greater than one since $`d|1-\zeta|\ge 2d\sin(\pi/d)>1`$. By the constant term of the fixed point polynomial, the product of the moduli of the other fixed points, with multiplicities, is $`|c|/|q|=1`$. Thus some other fixed point $`p`$ has modulus at least one and is repelling too.

Take a small disk about $`p`$ on which its contracting inverse branch maps into the disk. The disk contains a point eventually mapping to 0. Otherwise every iterate there omits both 0 and a fixed preimage of 0, hence the iterates are normal by Montel's theorem, impossible by their derivatives at the fixed point. Connect this point to 0 by forward iteration and extend backward by the inverse branch. This gives a two-sided sequence $`x_i`$ with $`x_0=0`$, tending to $`p`$ in negative time and equal to $`q`$ for $`i\ge2`$. There is no other visit to 0.

## 2. Orbit equations in the whole coefficient space

Write $`(x,y,h)\in\mathbb C^k\times\mathbb C^k\times\mathbb C^{n-2k}`$. The special family used for producing paths is

```math
g_{b,P}(x,y,h)=(P(x)-by,\ x,\ h/2),
```

with $`P_i(x)=x_i^d`$ plus arbitrary terms of total degree below $`d`$ including the constant. Here subscripts on a vector polynomial denote its components. For $`b\ne0`$ the inverse sends $`(X,Y,H)`$ to $`(Y,(P(Y)-X)/b,2H)`$. We work first near the limit $`b=0`$ with $`P_i=P_0(x_i)`$.

Use $`k`$ copies of the orbit in Section 1, and take $`h=0`$. Repeat the sequence construction of Section 1 of the [proof](proof.md) in the full coefficient space of maps of degree at most $`d`$. Replace the first $`k`$ scalar orbit equations at time zero by specifying the vector of first coordinates there, $`u\in\mathbb C^k`$. For the derivative inverse the only change is the coefficient in each first-coordinate recurrence. It is now $`P_0'(x_i)`$ at time $`i\ne0`$. These numbers are nonzero, and outside a finite middle interval their reciprocals have modulus at most a constant strictly below one, by repulsion at both ends. The divided cut shift therefore has powers bounded by $`C\rho^j`$ at power $`j`$ for some $`\rho<1`$, since each product encounters the exceptional interval at most once before stopping or continuing along a tail. The same Neumann series gives an inverse on sequences with limits.

We obtain the holomorphic sequence $`Y(g,u)`$ and $`k`$ remaining equations $`H(g,u)=0`$. Every zero for an automorphism gives a heteroclinic orbit as in the proof. The two limit saddles have exactly $`k`$ unstable directions and $`n-k`$ stable ones by perturbation. At a simple zero the selected plaques are transverse. Indeed a common tangent evolves to a bounded variational orbit tending to zero at both ends. The derivative inverse for the modified equations represents this tangent sequence by its $`u`$-increment, which must then belong to the kernel of $`H_u`$. Conversely a nonzero kernel vector differentiates to a variational orbit tending to zero at both ends, tangent to both manifolds, as in the proof.

At $`b=0`$ in the special family the positive-time $`x`$-coordinates from index one onwards are independent of $`u`$. From time two they are the continued repelling fixed point by inverse contraction, and at time one the unique preimage near $`(c,\ldots,c)`$, with invertible derivative there. Thus

```math
H(g_{0,P},u)=P(u)-v(P),
```

where $`v`$ is that preimage. At the reference point $`H_i=u_i^d`$. The lower coefficients of this residual can be prescribed freely near zero. The nonconstant ones agree with those of $`P`$, and the derivative of the constant terms with respect to the constants of $`P`$ is diagonal with entries

```math
1-\frac{\zeta}{1-d(1-\zeta)}\ne0.
```

Indeed for a scalar constant perturbation $`t`$ the fixed point satisfies $`q(t)=q(t)^d+c+t`$ and the chosen preimage is $`\zeta q(t)`$. This proves the assertion by the implicit function theorem.

## 3. Counting branches through arbitrary perturbations

On a sufficiently small closed polydisk $`|u_i|\le r`$ the residual is defined on a neighborhood. For $`g`$ close enough to the reference map put $`H_i=u_i^d+E_i`$. With $`\|f\|_r=\sum_\alpha |f_\alpha|r^{|\alpha|}`$ on Taylor series, we may ensure $`\max_i\|E_i\|_r<r^d/2`$ by Cauchy's estimates on a larger polydisk. In particular no common zeros lie on the boundary.

Here are details of finiteness and multiplicity for this family. Divide each Taylor monomial by the first available $`u_i^d`$, keeping as remainder those with every exponent below $`d`$. Then

```math
f=Rf+\sum_i u_i^d Q_i f,\qquad \sum_i\|Q_i f\|_r\le r^{-d}\|f\|_r .
```

On the common zeros we can replace the sum by $`-\sum_i E_i Q_i f`$, a new series of at most half the original norm. Iterating shows that the restrictions of all polynomials to the zeros lie in the span of the $`D`$ remainder monomials, by convergence in that finite-dimensional space. Since polynomials interpolate arbitrary data on any finite set of distinct points, there are at most $`D`$ distinct zeros.

Their total Brouwer degree is $`D`$ by homotopy to $`(u_i^d)_i`$, which has $`D`$ oriented simple preimages of a generic small value. Each isolated holomorphic zero has positive local degree. To see this on a small isolating ball, perturb the map by a small complex scalar times the displacement from that zero to make the derivative there invertible. A sufficiently close regular value then has at least one preimage inside, and all preimages have positive orientation. The perturbations preserve degree by the boundary condition. This also shows that simple zeros contribute one.

Using these local degrees as multiplicities gives a continuous multiset of $`D`$ points. Indeed on disjoint small isolating balls the counts are preserved by any sufficiently small change of $`g`$, with the full count already accounted for. A continuous multiset along an interval admits a continuous enumeration. Induct on its size. Where there are at least two distinct points, split locally into separated smaller clusters and use induction. Glue enumerations on successive compact subintervals by permuting at their common endpoints, exhausting each open interval of nontotal collision in both directions. At a total collision every entry must tend to the common point by continuity of the multiset. This proves the claim even when there are infinitely many collisions.

## 4. A total collision at an automorphism

On the scalar subfamily, apply Weierstrass preparation of degree $`d`$ to the remaining equation in $`u`$. At $`b=0`$ its monic polynomial is exactly the scalar residual of Section 2, all of whose roots stay in the preparation disk. The Jacobian of its $`d`$ lower coefficients with respect to the $`d`$ lower coefficients of $`P`$ is therefore invertible there by Section 2. For every sufficiently small nonzero $`b`$, adjust these coefficients holomorphically so that the prepared polynomial is $`u^d`$. Take the product of $`k`$ copies at this same $`b`$. The orbit equations decouple by uniqueness of the modified solution. The origin is now the only zero in our polydisk (the local degree of the decoupled powers times units is already $`D`$), with $`H_u=0`$. Denote the automorphism by $`f`$ and the corresponding intersection by $`z`$.

At the same $`b`$ choose a nearby split endpoint with $`D`$ simple zeros. Such endpoints follow immediately by varying the scalar prepared polynomials independently. In Section 5 we choose a particular one to exhibit all permutations. Connect $`f`$ to it by a short coefficient path at fixed $`b`$ in the special family. The relevant $`P`$-coefficient neighborhood may be taken convex. This family is contained in an irreducible component of degree-$`d`$ automorphisms by irreducibility of its parameter space. Mark the two saddles on their local sheets throughout.

Every sufficiently close admissible path starting at $`f`$ lies in the full neighborhood of Section 3 and ends where the $`D`$ points are distinct simple zeros. Enumerate the roots along the path there. Substitution in $`Y_0(g,u)`$ gives $`D`$ continuous lifts, all starting at $`z`$. The endpoints are distinct by the first $`k`$ coordinates. This proves the claimed obstruction without confining the perturbed path to our special family.

## 5. Full symmetric monodromy on the split intersections

We first construct finitely many loops at $`b=0`$ using the free residual coefficients of Section 2. Take the split base system $`H_i=p_a(u_i)`$, where $`a>0`$ is small and

```math
p_a(t)=t^d-da^{d-1}t .
```

Its roots are 0 and $`d^{1/(d-1)}a\omega`$ for $`\omega^{d-1}=1`$. For $`p_a(t)+s`$ the collision parameters are $`(d-1)a^d\omega`$, all simple branch values, with double root $`a\omega`$. Along the ray from 0 to one such value, the branches starting at 0 and $`d^{1/(d-1)}a\omega`$ meet. This follows by setting $`t=\omega x`$ and tracking the two real roots on either side of $`a`$. A small loop about the value reached along that ray interchanges just these two roots.

Fix coordinate $`i`$, keep the other equations unchanged and let $`v`$ range over the tuples of their roots. Choose a complex linear form $`\ell`$ distinguishing this finite set (take zero when $`k=1`$). In equation $`i`$ replace $`p_a(u_i)`$ by

```math
p_a(u_i)+s+\eta\ell(u_{\ne i}).
```

Introduce a sufficiently small $`\eta\ne0`$ from zero at $`s=0`$. The branch values in $`s`$ are now individually separated,

```math
(d-1)a^d\omega-\eta\ell(v).
```

A loop around just one such value, reached along a path and retraced after the loop, effects one transposition in the corresponding slice and fixes every other slice. In the target slice choose the approach to be the small deformation of the original radial approach in the scalar coordinate $`s+\eta\ell(v)`$. Detours around the other slices' branch values do not change the target continuation since they are regular values in that slice. Undo $`\eta`$ on return. This realizes each edge joining a zero coordinate to any of its nonzero alternatives with all other coordinates fixed. The graph of these edges on the $`D`$ tuples is connected. The transpositions generate the full symmetric group.

Choose $`a`$ small and then these finitely many loops sufficiently small to stay in the free coefficient chart. Transfer them back to $`P`$ there. At $`b=0`$ the residual has $`D`$ simple zeros throughout the loops. Compactness and the implicit function theorem preserve this along all loops at the same sufficiently small nonzero $`b`$, keeping their $`P`$-paths fixed. The permutations persist by continuation of the base labeling as $`b`$ varies. Choose this $`b`$ in Section 4 and the transferred split base as endpoint. All loops asserting monodromy for the example are now loops of actual polynomial automorphisms in the chosen component. The limit map was used only for constructing them.

The permutation statement concerns continuation of the selected simple intersections on loops. It does not by itself obstruct path lifting from a transverse point. The obstruction at $`f`$ is the simultaneous splitting of a single initial point over every nearby path with a split endpoint.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
