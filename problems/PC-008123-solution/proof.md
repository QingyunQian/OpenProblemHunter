# An open patch of triangular orbits

I construct a counterexample in $`\mathbb R^{14}`$. The dimension is only an upper bound for this construction. The argument does not decide the lowest possible counterexample dimension.

## 1. Target chord lengths

Take the unit circle in the first two coordinates. Let $`p_i`$ be its points at angles $`2\pi i/3`$, $`i=0,1,2`$, and $`t_i`$ their positively oriented unit tangents. Indices are cyclic. Set

```math
d=\sqrt3,\qquad h=d/16,\qquad
 D(u,v)=d+(v-u)/2+h(u^2+v^2+4uv).
```

We will realize $`D(u,v)`$ as the distance from the point of parameter $`u`$ on arc $`i`$ to that of parameter $`v`$ on arc $`i+1`$, for all sufficiently small $`u,v`$. The orientation of the arguments matters.

This suffices locally because

```math
D(u,v)+D(v,w)+D(w,u)=3d+2h(u+v+w)^2.
```

Every triple with $`w=-u-v`$ is stationary with respect to all three endpoint parameters. At a vertex the derivative of the perimeter is the scalar product of the velocity of that vertex with the difference of the incoming and outgoing unit chord vectors. Thus the billiard rule holds, with signed components and without a choice of arclength scale.

## 2. Exact realization of all three distance functions

Choose a small $`\epsilon>0`$, put $`a=1/8+\epsilon^2/3`$, and write

```math
r(u)=1-au^2,\qquad y(u)=u+u^3/16,\qquad
 B_i(u)=r(u)p_i+y(u)t_i .
```

We need a normal part $`Z_i`$ in the fixed orthogonal complement of the plane. Its required squared norm is

```math
n(u)=(d+hu^2)^2+u^2/4-r(u)^2-r(u)-1-y(u)^2
      =\epsilon^2u^2+O(u^4).
```

Indeed $`|B_i(u)-p_{i+1}|^2+n(u)=D(u,0)^2`$, and with $`p_{i-1}`$ in place of $`p_{i+1}`$ this equals $`D(0,u)^2`$. These identities follow from $`p_i\cdot p_{i+1}=-1/2`$, $`t_i\cdot p_{i+1}=d/2`$, and $`dy(u)=u(d+hu^2)`$.

Let $`\Delta_i(u)=B_i(u)-p_i`$. Define the bivariate polynomial

```math
G(u,v)=-\frac{D(u,v)^2-D(u,0)^2-D(0,v)^2+d^2}{2}
 -\Delta_i(u)\cdot\Delta_{i+1}(v).
```

It is independent of $`i`$. It has only mixed monomials, of degrees one through three in each variable. Crucially its $`uv`$ coefficient is zero. In the squared distance the coefficient is $`8dh-1/2=1`$, and $`t_i\cdot t_{i+1}=-1/2`$. Denote the coefficients of $`G`$ by $`g_{js}`$.

In nine normal dimensions choose vectors $`c_{ij}`$, $`i=0,1,2`$, $`j=1,2,3`$, with

```math
c_{ij}\cdot c_{i+1,s}=g_{js}.
```

Within each arc require the three vectors to be mutually orthogonal, and set $`|c_{i1}|^2=\epsilon^2/4`$. To see existence, the leading Gram block for the three first-degree vectors is $`(\epsilon^2/4)I_3`$. Each unordered pair of distinct arcs has been specified in only one orientation. All cross-block entries are fixed. Choose the six remaining diagonal entries equal and sufficiently large that the Schur complement of the leading block is positive definite. This completes a positive definite Gram matrix. No small bound on the higher coefficients is required.

Set $`C_i(u)=\sum_{j=1}^3c_{ij}u^j`$. Take three more mutually orthogonal unit normals $`e_i`$ orthogonal to these nine dimensions. Define

```math
Z_i(u)=C_i(u)+e_i u\sqrt{\frac{n(u)-|C_i(u)|^2}{u^2}},\qquad
 A_i(u)=B_i(u)+Z_i(u).
```

The quotient extends to a smooth even function with value $`3\epsilon^2/4>0`$ at zero. The signed factor $`u`$ makes the arc smooth through zero. We have $`|Z_i|^2=n`$ and $`Z_i(u)\cdot Z_{i+1}(v)=G(u,v)`$. Expanding squared distances now gives exactly $`|A_i(u)-A_{i+1}(v)|^2=D(u,v)^2`$. The desired positive root applies in a neighborhood of zero.

The central jets are particularly useful:

```math
A_i(0)=p_i,\quad A_i'(0)=t_i+q_i,\quad |q_i|=\epsilon,\quad
 A_i''(0)=-2ap_i+2c_{i2} .
```

Here $`q_i`$ is normal to the plane and perpendicular to $`c_{i2}`$. The last facts use within-arc orthogonality and evenness of the quotient. In particular both $`-p_i`$ and $`A_i''(0)`$ are perpendicular to $`t_i+q_i`$, and their mutual scalar product is $`2a>0`$.

## 3. A short-chord criterion

For a regular curve $`\gamma`$ and distinct parameter points $`s<t`$, let $`P`$ project perpendicular to their chord. From $`P\int_s^t\gamma'(x)\,dx=0`$ one has

```math
P\gamma'(s)=-\int_s^t\frac{t-x}{t-s}P\gamma''(x)\,dx,\qquad
 P\gamma'(t)=\int_s^t\frac{x-s}{t-s}P\gamma''(x)\,dx .
```

Thus the projected endpoint velocities have strictly negative dot product if every pair of projected accelerations along the interval has strictly positive dot product. One can use any short lift of a parameter arc. This observation also proves openness of strict negative chord twist near the unit circle in the $`C^2`$ topology. For chords bounded away from the diagonal use compactness and the strict circle inequality. For shrinking chords the projected accelerations tend uniformly to the same nonzero circle acceleration.

## 4. Gluing without losing niceness

Start with the circle and add $`u q_i`$ times a fixed smooth cutoff supported in a small parameter patch around each of the three centres, identically one nearer the centre. The local coordinate $`u`$ is angular increment. Choose disjoint patches. For sufficiently small $`\epsilon`$ this base curve $`\gamma_0`$ is an embedding of positive curvature with strictly negative chord twist by Section 3. The estimate only uses the sizes of the $`q_i`$. Its position and first derivative agree with the desired central jets, and its central second derivative is $`-p_i`$.

Fix such an $`\epsilon`$ and the finite Gram construction from now on. In a central patch write the base as $`\gamma_{0,i}(u)`$. Choose a smooth cutoff $`\chi`$ between zero and one, supported in $`(-1,1)`$ and equal to one on $`[-1/2,1/2]`$. For small $`\delta`$ define $`b_i(0)=b_i'(0)=0`$ and

```math
b_i''(u)=\chi(u/\delta)\,[A_i''(u)-\gamma_{0,i}''(u)] .
```

Extend the right side by zero off the small interval, and integrate twice on the fixed patch. Add $`b_i`$ to the base after multiplying by another **fixed** smooth cutoff equal to one near the centre and vanishing outside the patch. The new curve $`\gamma_\delta`$ agrees exactly with $`A_i`$ for $`|u|<\delta/2`$. The corrections are $`O(\delta)`$ in $`C^1`$ and are $`O(\delta)`$ in $`C^2`$ off any fixed neighborhoods of the centres. This follows by integrating a bounded acceleration supported on an interval of length $`2\delta`$. Constants may depend on $`\epsilon`$.

Consequently for all sufficiently small $`\delta`$ we have an embedding, by $`C^1`$ openness for compact regular embeddings. To verify curvature and the strict twist, suppose first that endpoints of a sequence of bad chords as $`\delta\to0`$ have distinct limiting parameters. This contradicts $`C^1`$ convergence and the base inequality. For coalescing endpoints off the three centres Section 3 and local $`C^2`$ convergence apply. For coalescence at centre $`i`$ the chord directions tend, up to sign, to the direction $`t_i+q_i`$ by uniform convergence of velocities. Every acceleration on the short intervening interval is within $`o(1)`$ of the fixed segment

```math
\operatorname{conv}\{-p_i,-2ap_i+2c_{i2}\}.
```

This is exactly why the inner cutoff was applied to the **acceleration**. The segment is perpendicular to the limiting velocity and any two of its points have dot product bounded below by the minimum of the two squared endpoint norms and $`2a`$, a positive number. The same strict positivity holds for the chord-projected accelerations for large sequence index. Section 3 rules out the bad chord. The identical segment argument with projection perpendicular to the point velocity proves nonzero curvature there, and elsewhere this follows by $`C^2`$ convergence.

The inequality also excludes all tangent chords and all trisecants. Indeed for fixed starting point $`s`$ the tangential component of the outgoing unit chord has derivative in the other parameter

```math
\frac{\langle P\gamma_\delta'(s),P\gamma_\delta'(t)\rangle}
 {|\gamma_\delta'(s)|\,|\gamma_\delta(t)-\gamma_\delta(s)|}<0 .
```

Around the open parameter circle cut at $`s`$ it decreases from $`1`$ to $`-1`$. Two points on the same ray from $`s`$ are impossible, so a line cannot contain three points of the wire. Moreover the successor in the billiard rule is unique. This verifies all the global hypotheses.

## 5. Positive invariant area

Take $`|u|,|v|<\delta/5`$, so $`|-u-v|<\delta/2`$. By Sections 1 and 4 the directed chord between the first two arcs returns after three steps. All three points are distinct. In these coordinates the invariant area element is $`|D_{uv}|\,du\,dv`$: differentiate the initial tangential component $`-D_u/|A_0'(u)|`$ in $`v`$ and multiply by the initial arclength differential. Here $`D_{uv}=4h=\sqrt3/4`$. The patch alone therefore has area $`\sqrt3\,\delta^2/25>0`$.

The program checks the polynomial identities and the mixed derivative symbolically. The global argument is independent of numerical sampling.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
