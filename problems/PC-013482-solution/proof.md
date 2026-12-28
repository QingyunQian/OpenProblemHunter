# Two inverse branches join off the invariant line

The answer to the stated intersection question is **no**. In fact we can prescribe any $`0<|\lambda|<1`$, and the failure persists under arbitrarily small restrictions of the base. It occurs inside an attracting basin.

The [supplement](basin.md) proves that the whole attracting basin in this example is connected over every small disk and the slice contains infinitely many components. It also gives examples in every degree from four onward with two distinct Julia critical values.

## The polynomial

Use a temporary fiber coordinate $`x`$. Put

```math
b=\frac23,\quad A=\frac{27}{4}(1-\sqrt b),\qquad
P(x)=(1-Ax^2(1-x))^2.
```

Consider

```math
(z,x)\longmapsto(\lambda z,P(x)+z(1-x)^2).
\tag{1}
```

For the required monic version take $`s=A^{2/5}`$ and $`w=sx`$, so the fiber polynomial is $`sP(w/s)+sz(1-w/s)^2`$. Its leading coefficient is $`A^2/s^5=1`$ and its degree is six.

We record the one-variable geometry.
* $`P(b)=b`$ and $`P'(b)=0`$. Also $`P(0)=P(1)=1`$, $`P'(0)=0`$ and $`P'(1)=2A>1`$. Thus the critical value 1 is repelling. The cubic factor inside the square has a negative real zero, so 0 is another critical value. It lies on the Julia set as a preimage of 1.
* On $`[b,1]`$ the factor $`1-Ax^2(1-x)`$ is positive, increasing and strictly convex. Thus $`P`$ is strictly convex there, with $`b<P(x)<x`$ on $`(b,1)`$ by the endpoint values. All points of $`[b,1)`$ converge to $`b`$.
* Zero is a strict nondegenerate local maximum on the real line. For all small $`t>0`$ there are two nearby real points

```math
x_-(t)<0<x_+(t),\qquad P(x_\pm(t))=1-t.
```

On the interval between them $`1-t\le P(x)\le1`$. Both endpoints are in the basin of $`b`$.

### The endpoints are in distinct fiber components

On any one-variable Fatou component containing one of these endpoints, the iterates converge locally uniformly to $`b`$. Indeed they do so on a neighborhood, and normality and the identity theorem determine every subsequential limit. In particular the component avoids 0.

If both endpoints lay in this same component, join them by a path there. Complete a loop by following its complex conjugate backwards. The loop lies in the basin by reality. It has odd winding number about 0, since the change of argument between the opposite-sign endpoints is an odd multiple of $`\pi`$ and the return doubles it. Hence 0 lies in a bounded component of the complement of the loop. On the loop $`P^n-b`$ tends uniformly to zero. The maximum principle in that bounded component gives $`P^n(0)\to b`$, contradicting $`P^n(0)=1`$ for $`n\ge1`$.

## A uniform strip in the attracting basin

We need a uniform estimate because the endpoints approach the Julia set as the base disk shrinks. The fixed point $`(0,b)`$ is attracting, with eigenvalues $`\lambda,0`$. Denote its open basin by $`\mathcal B`$.

**Claim.** There exist $`\epsilon,\delta>0`$ such that

```math
|z|<\epsilon,\quad 0<t<\delta,\quad t\text{ real}
\quad\Longrightarrow\quad (z,1-t)\in\mathcal B.
```

In the distance coordinate $`u=1-x`$ the equation is

```math
u_{j+1}=H(u_j)-z_j u_j^2,\qquad H(u)=1-P(1-u),\quad
H(u)=m u+O(u^2),\quad m=2A>1.
```

Let $`r_0=t`$, $`r_{j+1}=H(r_j)`$ on the real line. Choose $`1<\ell<m<M`$ and $`\delta`$ small so that $`\ell r\le H(r)\le Mr`$ for $`0<r\le\delta`$, with $`M\delta<1-b`$. At the first $`N`$ with $`r_N\ge\delta`$ we have

```math
r_N\in[\delta,M\delta],\qquad
\sum_{j<N}r_j\le M\delta/(\ell-1).
```


Start $`u_0=t`$. Write $`e_j=|u_j-r_j|/r_j`$. Whenever $`j<N`$ and $`e_j\le1`$, the polynomial expansion gives

```math
|H(u_j)-H(r_j)|\le(m+C r_j)|u_j-r_j|,\qquad
r_{j+1}\ge (m-Cr_j)r_j.
```

The perturbation has modulus at most $`4|z|r_j^2`$. Reducing $`\delta`$ if needed and adjusting a constant $`C_1`$, we have

```math
e_{j+1}\le(1+C_1 r_j)e_j+C_1 |z|r_j.
```

Iteration, or adding $`|z|`$ to both sides, bounds $`e_j\le C_2 |z|`$ up through $`N`$, with $`C_2`$ independent of $`t`$. Choosing $`\epsilon`$ so that $`C_2\epsilon<1`$ justifies the induction. The exit segment

```math
\{(0,1-r):\delta\le r\le M\delta\}
```

is compact in the open basin. Since $`|z_N|\le|z|`$ and $`|u_N-r_N|\le M\delta C_2|z|`$, a further uniform reduction of $`\epsilon`$ puts every exit in the basin. This proves the claim for complex multipliers as well.

## A path over any base disk

Join the endpoints by the real parameter $`x\in[x_-(t),x_+(t)]`$, lifting it to

```math
(z(x),x),\qquad z(x)=\frac{1-t-P(x)}{(1-x)^2}.
```

The two ends have $`z=0`$, and $`|z(x)|\le4t`$ for small $`t`$. Every point of the lifted path maps under (1) to $`(\lambda z(x),1-t)`$. By the claim the entire path belongs to $`\mathcal B`$. Choose $`4t`$ smaller than both $`\epsilon`$ and the radius of the prescribed base disk. The base coordinate stays in the disk thereafter.

The attracting basin is contained in the normality set. Thus one two-dimensional Fatou component contains the path. Each of the two entire fiber components through its endpoints also belongs to this basin at $`z=0`$, hence to the same two-dimensional component by connectedness. Conversely restriction of normality to the invariant line puts the slice inside the one-dimensional Fatou set. The slice is consequently disconnected. This proves the failure of the proposed equality.

## Regular realization and interpretation

Even if a global regular model is desired, replace the first coordinate of (1) by $`q(z)=\lambda z+z^6`$. The leading homogeneous pair is $`(z^6,A^2 x^6)`$, without common nonzero zeros. The local argument applies on sufficiently small forward invariant base neighborhoods since it only used $`|z_j|\le |z|`$. A local linearizing coordinate on the base gives precisely the form in the question with holomorphic lower coefficients. For completeness, choose $`|\lambda|<\theta<\sqrt{|\lambda|}`$ and shrink to $`|q(z)|\le\theta |z|`$. The successive differences of $`\lambda^{-n}q^n(z)`$ are bounded by $`|\lambda|^{-1}(\theta^6/|\lambda|)^n |z|^6`$. The holomorphic limit has derivative one and conjugates $`q`$ to multiplication by $`\lambda`$. The lifted paths fit in the preimage of every sufficiently small linearizing disk.

The equality formulation is also the definition just before Section 8.2 of [Introduction to Fatou components in holomorphic dynamics](https://arxiv.org/pdf/2302.02669#page=22). The example shows why, when interpreting bulging statements such as the survey's Theorem 8.4 with a literal equality, the distinction matters. Extending an attracting region into two dimensions proves inclusion. Inverse branches can then join off the line. Here the two-dimensional component is in fact the one through $`(0,b)`$ since the positive endpoint lies in the same real basin interval as $`b`$ (on $`(0,b)`$ the image lies in $`[b,1)`$). Thus it is invariant in the sense of components. This construction leaves the weaker nonwandering question untouched.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
