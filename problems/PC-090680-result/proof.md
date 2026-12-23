# Uniform conductance variance and a process CLT for both orthogonal transfer diffusions

Milestones 1–3. Includes the vanishing-hopping process at zero flux in Theorem 8. The fixed transverse hopping problem remains open.

In the unit row-variance clock the variance is at most 9 for all times and channel counts. On compact intervals the centered process has a Gaussian limit with variance $`\frac{2}{15}(1-(1+6s)/(1+s)^6)`$, also the limit of the variances. The shared diagonal and the deficient symmetric diagonal variance leave this limit unchanged.

## Two laws in a common clock

Use the block convention of Bachmann, Butz and De Roeck (BBDR), Eqs. (11), (17), (19) and Theorem 8. Write $`A,B`$ for **increments**, in unit row-variance time $`s`$. In the ideal model this is the paper's time. For Theorem 8 at energy $`E`$ use $`s=s_{\rm paper}/(4-E^2)`$, with complex Brownian variance one. Let $`\eta=0`$ for ideal, $`1`$ for the Theorem 8 process. Put $`D=N+1-\eta`$. The transfer matrix starts at identity and gets left increment

```math
\begin{pmatrix}A&B\\\bar B&\bar A\end{pmatrix}.
```

Here $`A`$ is anti-Hermitian with independent circular upper entries of variance $`ds/N`$, imaginary diagonal of variance $`ds/N`$ independent across channels for $`\eta=0`$ and identical for $`\eta=1`$. Independently $`B`$ is complex symmetric with independent circular upper and diagonal entries of variances $`ds/D`$ and $`(2-\eta)ds/D`$ respectively. Diagonal noises are independent of strict upper noises.

For the first block column $`(U,V)^t`$ (vertical stacking) put

```math
r=VU^{-1},\quad X=U^{-*}U^{-1}=I-r^*r,\quad g=\operatorname{Tr}X.
```

Pseudo-unitarity and time reversal give $`U^*U-V^*V=I`$ and $`U^tV=V^tU`$, hence $`r=r^t`$, $`0<X\le I`$, $`rX=(rX)^t`$ and $`rr^*=I-X^t`$. These relations also follow by the product rule using the noises above. The eigenvalues of $`X`$ are the transmission eigenvalues.

## Identities including the diagonal terms

All contractions below suppress $`ds`$. Write $`\tau=\operatorname{Tr}/N`$, $`\Delta`$ for diagonal projection. Direct index pairing gives

```math
B C B^*= B^* C B=(\operatorname{Tr}(C)I+C^t-\eta\Delta C)/D,\qquad B C B=0,
```


```math
-A C A=\tau(C)I+\eta(C-\Delta C)/N,\qquad
 \bar A C A=(C^t+\eta(C-\Delta C))/N .
```

The latter two follow by pairing transposed off-diagonal entries and adding the common imaginary diagonal covariance when present. All errors below denoted $`O(N^{-1})`$ in matrix drift are in operator norm, uniformly for contractive factors.

Set $`W=A+B r`$. Since $`W^2=-I\,ds`$, the inverse update for $`U`$ multiplies on the right by $`I-W-I\,ds`$. Thus

```math
dX=-W^*X-XW-2X\,ds+W^*XW,\qquad
 dr=\bar B+\bar A r-rW-r\,ds-(\bar B+\bar A r)W .
```

Write $`m=\tau X`$, $`p_j=\operatorname{Tr} X^j`$, $`x_j=p_j/N`$. Cyclically tracing the first identity and using $`rr^*=I-X^t`$ gives exactly

```math
dg=dM-(g^2+R)ds/D,\quad R=p_2-\eta\sum_i X_{ii}^2,\qquad dM=-2\Re\operatorname{Tr}(B rX).
```

Indeed the $`A`$ contraction contributes $`g`$, and the $`B`$ contraction contributes $`g-\operatorname{Tr}[X(B X^t B^*)]`$ in drift units. Symmetry of $`rX`$ and circularity yield

```math
d[M]/ds=(4(p_2-p_3)-2\eta\sum_i|(rX)_{ii}|^2)/D.
```


## Uniform bound at every length

Let $`\mu=\mathbb E g>0`$ and $`v=\operatorname{Var}g`$. We have $`0\le R\le g`$, bracket rate at most $`4g/D`$, and

```math
\operatorname{Cov}(g,g^2)\ge\mu v+v^2/\mu,\qquad
 |\operatorname{Cov}(g,R)|\le\mu\sqrt v+v .
```

For the first use $`\mathbb E g^3\ge(\mathbb E g^2)^2/\mu`$ and for the second write $`g=\mu+(g-\mu)`$ in the bound on the absolute product. Therefore

```math
Dv'/2\le\mu(2+\sqrt v-v)+v-v^2/\mu .
```

At $`v=9`$ this is strictly negative for every $`\mu>0`$ by AM–GM. The initial variance is zero. No time-dependent Gronwall constant enters this bound.

## Three moments on compact time intervals

Let $`H=-W^*X-XW`$ be the noise in $`X`$. The drift of $`X`$ is

```math
F=-(2+m)X+2mI+O(N^{-1}).
```

For $`j,l\ge0`$ the contraction $`\tau(H X^j H X^l)/ds`$ is, up to $`O(N^{-1})`$,

```math
x_j x_{l+2}+x_{j+2}x_l-2x_{j+1}x_{l+1}
 +x_{j+2}(x_l-x_{l+1})+(x_j-x_{j+1})x_{l+2}.
```

The first three terms are from $`[A,X]`$. The other two pair $`XBr`$ with its adjoint and use $`\tau(r X^j r^*)=x_j-x_{j+1}`$. With $`x_0=1`$, the trace product rule for $`x_k`$ adds $`k/2`$ times the sum over $`j+l=k-2`$ to $`k\tau(F X^{k-1})`$. For $`k=1,2,3`$ the resulting drift up to $`O(N^{-1})`$ is

```math
f(x)=(-x_1^2,\ 2(x_1^2-2x_1x_2),\ 3(2x_1x_2-2x_1x_3-x_2^2)).
```

The martingale part is $`-2k\Re\tau(B r X^k)`$, with bracket rate bounded by $`4k^2/N^2`$ by the pairing formula. Thus for any fixed $`S`$, and $`a'=f(a)`$ with all initial entries one,

```math
\|\sup_{s\le S}|x(s)-a(s)|\|_{L^4}=O_S(N^{-1}).
```

Indeed integrate the drift difference, apply the fourth-moment martingale maximal inequality and deterministic Gronwall with a Lipschitz bound on the bounded range. With $`u=1+s`$, direct substitution gives

```math
a_1=u^{-1},\quad a_2=(2u^{-1}+u^{-4})/3,\quad
 a_3=8u^{-1}/15+u^{-4}/3-u^{-6}/5+u^{-7}/3 .
```


## Diagonal control without isotropy

In the strip law the two diagonal sums cannot simply be discarded. The drift of $`r`$ is $`-2r+O(N^{-1})`$ by the formula for $`\bar A C A`$. In $`d(rX)`$ the noise cross term has drift

```math
(\bar B+\bar A r-rA-rBr)H/ds
 =-m r+rX-mr+(1-m)rX+O(N^{-1}).
```

In order, these come from $`\bar B`$ against $`-XBr`$, $`-rA`$ against $`AX`$ and $`-XA`$, and $`-rBr`$ against $`-r^*B^*X`$. Adding the ordinary drifts gives $`-(2+2m)rX+O(N^{-1})`$.

Each individual entry of either matrix noise for $`X,rX`$ has mean square rate $`O(1/N)`$. Each summand is a matrix increment between two vectors of norms at most one. The strict upper independent coordinates give this bound by summing squared products. The common scalar diagonal satisfies it by Cauchy–Schwarz as well. Consequently, uniformly in $`i`$,

```math
\mathbb E\sup_{s\le S}(|X_{ii}-a_1|^2+|(rX)_{ii}|^2)=O_S(1/N).
```

For $`X_{ii}`$ subtract $`a_1'=-(2+a_1)a_1+2a_1`$, using the preceding estimate for $`m`$. For the other entry the starting value is zero. Integrate, apply the second-moment maximal inequality and Gronwall as before.

## Fluctuation limit

Set $`h=g-Na_1`$. Expanding the exact drift gives

```math
dh=dM+[-2a_1 h+a_1^2-a_2+\epsilon_N]ds,\qquad
 [M]'=4(a_2-a_3)+\zeta_N .
```

Both errors go to zero in expected supremum on $`[0,S]`$. In detail $`h`$ has bounded fourth maximal moment, $`h^2/D`$ vanishes, the denominator correction contributes $`(1-\eta)a_1^2`$, and the diagonal part of $`-R/D`$ contributes $`\eta a_1^2`$ by the entry estimate. The bracket's diagonal correction vanishes by the same estimate.

The continuous martingales converge in law in $`C[0,S]`$ to Brownian motion at deterministic clock $`\int_0^s4(a_2-a_3)\,dv`$ (integrand evaluated at $`v`$). For instance use the Brownian time-change theorem, extending after $`S`$ by independent Brownian increments. Uniform convergence in probability of the clocks and Brownian uniform continuity in probability suffice without independence of the clock. The linear integral equation is continuous in the driver by Gronwall. Uniform fourth moments upgrade convergence to convergence of first and second moments at each time. Thus after centering by the true mean the limit starts at zero and solves

```math
dY=-2a_1Y\,ds+2\sqrt{a_2-a_3}\,dW_{\rm real}.
```

Its variance solves $`V'=-4a_1V+4(a_2-a_3)`$ with $`V(0)=0`$, giving

```math
V(s)=\frac{2}{15}\left(1-\frac{1+6s}{(1+s)^6}\right).
```

For the vanishing-hopping strip, BBDR Theorem 8 at each fixed channel count also passes the first two conductance moments by continuity on transfer matrices and $`0\le g\le N`$. Rescaling time as above and taking $`N`$ then length to infinity gives $`2/15`$. The velocity-dependent noise at fixed hopping is outside the two covariance laws used here.

## Context and sources

[The maintainer's comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/5292#issuecomment-7988012969) already sketches fixed-time boundedness. The argument below proves a uniform bound, the crossover formula predicted in the transport literature and the orthogonal strip limit in the vanishing-hopping scaling. It does not assume isotropic eigenvectors or eigenvalue repulsion.

[Proposal #5292](https://github.com/OpenRSI-Foundation/physics-commons/issues/5292) · [arXiv 1204.0823](https://arxiv.org/abs/1204.0823) · [arXiv cond-mat/9612179](https://arxiv.org/abs/cond-mat/9612179) · [arXiv 2610.27532](https://arxiv.org/abs/2610.27532)
