# Exact impact-area reduction and the logarithmic correction to the wing

This supplement concerns the **straight, frozen, linear** kick $`X_0`$ of [Section 2](proof.md) at fixed disk radius $`B=B_*\ge1`$. It distinguishes the geometry of its wings from the later deflection cutoff in the true encounter. For $`x\to\infty`$,

```math
\boxed{\displaystyle B^2\,P(|X_0|>x)=
 \frac{2}{3x^2}+\frac{\tfrac32\log(4x)-\tfrac{37}8}{x^4}+o(x^{-4}).}
```

Even though close projections of the two stars are rare, they enter the first correction. Expanding each pole at fixed nonzero projected separation and then averaging the coefficients would give a divergent integral.

## Disk reduction

Write $`z=b_x+i b_y`$, $`q\in[-1,1]`$, $`l=\sqrt{1-q^2}`$, $`a=l/2`$, $`v=q\cos\phi+i\sin\phi`$, $`u=|v|`$. Conjugation of the complex transverse kick gives

```math
X_0=\mathrm{Re}\frac{l v}{z^2-a^2}.
```

For $`x>0`$ the condition $`X_0>x`$ describes a **disk** in the image plane $`y=z^2`$,

```math
\left|y-\left(a^2+\frac{l v}{2x}\right)\right|<\rho,\qquad
 \rho=\frac{l u}{2x}.
```

Intersect it with $`|y|\le B^2`$. The area Jacobian of the two inverse branches together is $`1/(2|y|)`$. The phases $`\phi,\phi+\pi`$ have opposite sign contributions, so for the two-sided tail use twice the positive probability. For $`x\ge (B^2-1/4)^{-1}`$ the intersection with the survey disk is automatic since $`|y|\le1/4+1/x`$. Thus only a two-dimensional integral remains,

```math
B^2 S_0(x)=\pi^{-1}\mathbb E_{q,\phi} I\left(\left|a^2+\frac{l v}{2x}\right|,\rho\right),\qquad
 I(d,\rho)=\int_{|y-d|<\rho}\frac{d^2y}{|y|}.
```

With the elliptic integrals in the **parameter** convention, polar integration at the origin gives

```math
I(d,\rho)=
 \begin{cases}
 4\rho\,\mathsf E(d^2/\rho^2),&d\le\rho,\\
 4d[\mathsf E(m)-(1-m)\mathsf K(m)],\quad m=\rho^2/d^2,&d>\rho .
 \end{cases}
```

Inside, integrate the distance to the boundary, whose term $`d\cos\theta`$ integrates to zero. Outside, integrate the chord $`2\sqrt{\rho^2-d^2\sin^2\theta}`$ over $`|\theta|<\arcsin(\rho/d)`$ using $`\sin\theta=\sqrt m\sin\alpha`$. For numerical stability one can write the second answer as $`\pi\rho^2\,{}_2F_1(1/2,1/2;2;m)/d`$, by the binomial series in the chord integral. Measure-zero cases are defined by continuity of the integral.

## Uniform expansion

Absorb the sign of $`q`$ in the phase so that $`q`$ is now uniform on $`[0,1]`$. Put $`\epsilon=2/x`$. Let $`Z`$ be uniform in the complex unit disk independently of $`\phi`$. Rescaling the small disk in the last integral gives

```math
B^2 x^2 S_0(x)=\int_0^1\frac{l\,dl}{\sqrt{1-l^2}}\,G(l,\epsilon/l),\quad
 G(l,t)=\mathbb E_{\phi,Z}\frac{u^2}{|1+t(v+uZ)|}.
```


Uniformly for $`0\le t\le1/4`$,

```math
G(l,t)=G_0(l)+t^2G_2(l)+O(t^4),\qquad
 G_0(l)=\frac{1+q^2}{2},\qquad
 G_2(l)=\frac3{64}(9q^4+2q^2-3).
```

Indeed $`|v+uZ|\le2`$, symmetry removes odd powers, and the second coefficient before phase averaging is $`3u^2(4q^2\cos^2\phi-u^2)/8`$ from the disk coordinate variances $`1/4`$. For larger $`t`$ the bound $`G(l,t)\le2/t`$ suffices. Among disks of radius $`tu`$, the integral of inverse distance is largest at the origin, as follows by integrating areas of intersections of concentric level disks with the translated disk. This also controls the possible singularity at a zero denominator. The continuous disk integral gives $`G(l,t)\to G(0,t)`$ as $`l\downarrow0`$ for fixed $`t>0`$.

The first term integrates to $`2/3`$. To order $`\epsilon^2`$ the next contribution, divided by $`\epsilon^2`$, is

```math
g\log(1/\epsilon)+C_o+C_i+o(1),\qquad g=G_2(0)=3/8,
```

where

```math
C_o=\int_0^1\left[\frac{G_2(l)}{\sqrt{1-l^2}}-g\right]\frac{dl}{l}
 =\frac3{64}(-14+8\log 2),
```


```math
C_i=\lim_{R\to\infty}\left[\int_0^R s(G(0,1/s)-1)\,ds-g\log R\right].
```

To justify the split, take any fixed $`R\ge4`$ and split at $`l=R\epsilon`$. Inside, substitute $`l=\epsilon s`$ and use the bounds above for dominated convergence. Outside, the remainder after division is bounded by a constant times $`\epsilon^2\int_{R\epsilon}^1 l^{-3}(1-l^2)^{-1/2}\,dl=O(R^{-2})`$ as $`\epsilon\downarrow0`$. The displayed $`C_o`$ follows by substituting $`q`$ and integrating $`3[-9q^2-11+8/(1+q)]/64`$. Finally send $`R`$ to infinity.

For the inner constant set

```math
M(r)=\frac1{2\pi}\int_0^{2\pi}|1+r e^{i\theta}|^{-1}\,d\theta,\qquad
 C_M=\lim_{R\to\infty}\left[\int_0^R s(M(1/s)-1)\,ds-\tfrac14\log R\right].
```

The logarithmic singularity at $`r=1`$ is integrable and $`M(r)=1+r^2/4+O(r^4)`$ near zero. At $`l=0`$, $`v`$ is uniform on the unit circle and $`v+Z`$ has uniform phase independent of its radius $`r_0`$, distributed as $`|1+Z|`$. Hence

```math
C_i=\mathbb E r_0^2\,C_M-\tfrac14\mathbb E[r_0^2\log r_0]
 =\tfrac32 C_M-\tfrac18 .
```

Use $`s=r_0\,w`$ in the integral. The residual convergence is uniform after this substitution since $`R/r_0\ge R/2`$. The log moment is $`1/2`$ by averaging $`|1+r e^{i\theta}|^2\log|1+r e^{i\theta}|`$ in angle for $`r<1`$, giving $`r^2`$ from the first Fourier mode, and then averaging over disk radii.

For completeness, $`C_M`$ is the constant term at $`p=-2`$ of

```math
J(p)=\int_0^\infty r^{p-1}M(r)\,dr
 =\frac{\Gamma(p/2)\Gamma((1-p)/2)}
 {2\Gamma(1-p/2)\Gamma((1+p)/2)}.
```

Indeed subtract $`1+r^2/4`$ on $`(0,1)`$ to continue the integral and add back $`1/p+1/[4(p+2)]`$. With $`r=1/s`$ the constant term is exactly the stated finite part, including the $`-1/2`$ from $`1/p`$. To derive the identity initially for $`0<p<1`$, write $`2\pi J(p)`$ as the plane integral of $`|y|^{p-2}|y-1|^{-1}`$. Insert the two Gamma integrals for the inverse powers of squared radii with parameters $`A=1-p/2`$, $`B'=1/2`$. The plane Gaussian integral in the two auxiliary variables $`h,k`$ is $`\pi(h+k)^{-1}\exp[-hk/(h+k)]`$. Put $`h=zt,k=z(1-t)`$ and integrate $`z`$ to get $`\Gamma(A+B'-1)`$ times a beta integral with arguments $`1-B',1-A`$, with prefactor $`\pi/[\Gamma(A)\Gamma(B')]`$. This gives the displayed identity. Expanding by the Gamma recurrence and duplication formulas,

```math
J(-2+\delta)=\frac{1}{4\delta}+\tfrac12\log2-\tfrac14+O(\delta).
```

Consequently $`C_i=\tfrac34\log2-\tfrac12`$, and substitution of $`\epsilon=2/x`$ gives the result.

## Density and a numerical check

For clarity the leading density can be controlled separately, without differentiating a little-oh remainder. In the transverse kick plane the two-to-one change of variables gives density

```math
\frac{2}{\pi B^2|F|^4}\left|1+\frac{4}{l\overline F}\right|^{-1}
```

on its image. For large positive $`x`$ the impact cutoff is automatic. Integrate on $`F=(x/u)e^{i\arg v}(1+i t)`$ perpendicular to the projected velocity. Multiplying the one-sided density by $`B^2 x^3`$ gives the expectation over $`q,\phi`$ of

```math
\frac{2u^2}{\pi}\int_{\mathbb R}
 \frac{(1+t^2)^{-3/2}\,dt}
 {|1-i t+4v/(lx)|}.
```

For $`l\ge8/x`$ the integrand is dominated by $`2(1+t^2)^{-2}`$. Its limiting contribution after the prefactor and averaging is $`\mathbb E u^2=2/3`$. For $`l<8/x`$ put $`s=lx/4`$ and $`y=st-\sin\phi`$. The integral is bounded by a constant times $`1+\log^+(1/|s+q\cos\phi|)`$, by integrating on $`|y|<1`$ and bounding the remaining integral by $`\int (1+((y+\sin\phi)/s)^2)^{-3/2}dy=2s`$. Here $`0<s<2`$ and $`\partial_s(s+q\cos\phi)\ge1/2`$ for large $`x`$, so integration over these separations gives $`O(x^{-2})`$. Symmetry supplies the negative wing.

[disk.py](disk.py) evaluates the disk integral by splitting at $`d=\rho`$ in both angular coordinates. The table uses 360 nodes per subinterval per coordinate, with the 180-node comparison printed by `check.py`. No three-body data enter this calculation.

| $`x`$ | $`B^2 S_0(x)`$ from disks | Through the logarithmic and constant corrections | $`x^4`$ times difference |
|---:|---:|---:|---:|
| 2 | .12700408 | .07255181 | .8712 |
| 4 | .03975393 | .03984590 | −.02354 |
| 8 | .01050908 | .01055671 | −.1951 |
| 16 | .002627141 | .002628784 | −.1077 |
| 64 | .0001629797 | .0001629805 | −.01380 |
| 256 | .00001017387 | .00001017387 | −.00129 |

The expansion can be poor in the core. It is an asymptotic result about $`X_0`$. Extrapolating it beyond the deflection or binary-survival scales of [the full model](proof.md) is unjustified.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
