# Strict normal observers and a change of sign at a calculable domain size

This example enforces the more restrictive interpretation of the slice condition. At **every** smoothing length under consideration the smoothed field is the future unit normal to the very same CMB proper-time slice. I find an exact plateau in smoothing length, but a change of sign as the averaging region grows. With spatial frequency $`N`$ and domain side $`L`$, the first critical side satisfies

```math
L_{\rm crit}=\frac{c_*}{N}+O(N^{-2}),\qquad
 \boxed{0.6398813229<c_*<0.6398813230}.
```

The fine vorticity contribution grows like $`N^2`$ on the full torus. The net change remains finite and positive because of the shear change.

## A nonlinear family without residual coarse tilt

Use the same flat torus, proper time, geodesic extension, isotropic test radiation and sign of $`K`$ as in [the main solution](proof.md). Here $`N`$ indexes the vortical mode, not the order of the density kernel. Take $`N=4j+1\ge13`$, $`A=9/40`$, $`H=.18`$ and

```math
R=H^2 r(x),\quad r(x)=3+2\sum_{i=1}^{11}(1-i/12)\cos(ix),\quad
 p=(0,w,0),\quad w=A\sin(Nx),\quad \gamma=\sqrt{1+w^2}.
```

The function $`r`$ is two plus the order-12 Fejér kernel and ranges from 2 to 14. In particular $`r(\pi/2)=2`$. With $`\rho=R/\gamma`$ the initial rest density has a peak at least $`14/3`$ times its mean. Set

```math
b=-H,\qquad s=\mathcal P(Rw),\qquad
 a=(R\gamma+s^2-H^2)/(-2H).
```

The same Einstein–dust constraint identities as before hold, since $`-2b'=0`$ and $`s'=Rw`$. The construction is for a regular initial slice at each finite $`N`$. No uniform interval of evolution in $`N`$ is assumed.

Put $`\ell_0=2\pi/N`$. A box of width $`\ell_0`$ followed by any periodic Gaussian of variance $`(\ell^2-\ell_0^2)/12`$ for $`\ell\ge\ell_0`$ annihilates the spatial momentum. So does a box of any integer multiple of $`\ell_0`$. Normalizing gives $`\bar u=n`$, which is exactly dipole-free, geodesic in Gaussian time and orthogonal to the slice. Even averaging the full vector and renormalizing its timelike result in the chosen frame would give $`n`$. Thus all such widths have **identical** $`Q_D[\bar u]`$ at fixed $`N`$. This is a controlled plateau. No assumption about a filter that leaves transverse rotation is used. Changing $`N`$ varies the fine realization, whereas changing $`\ell`$ holds it fixed.

## Finite-domain formula

Write $`\zeta=s/H`$ and use $`\langle\,\cdot\,\rangle`$ for the common average over the interval of length $`L`$ in $`x`$. Put $`a_0=\theta_n/H`$, $`b_0=\theta_u/H`$. The [kinematical identity](proof.md) now reads

```math
\begin{aligned}
 a_0&=(r\gamma+3+\zeta^2)/2,\\
 b_0&=(r\gamma^2+\gamma+2/\gamma+\gamma\zeta^2)/2,\\
 d&=w^2(1-r\gamma-\zeta^2)-2s w'/(H^2\gamma),\\
 \Delta Q/H^2&=\langle d\rangle
  -\tfrac23\left(\langle a_0\rangle^2-\langle b_0\rangle^2\right).
 \end{aligned}
```

To see the cancellation directly, the fine projected matrix $`JM`$ in that identity is

```math
\begin{pmatrix}
 -\gamma a&w'-\gamma s&0\\
 -s/\gamma&-b/\gamma&0\\
 0&0&-\gamma b
 \end{pmatrix}.
```

The difference between the coarse and fine twice-sums of principal order-two minors is $`-2w^2 ab-2s w'/\gamma=H^2d`$. There is no isolated $`(w')^2`$ left, although the individual tensors contain it. In fact $`2\omega_u^2=(w')^2/(2\gamma^2)`$. Over a full period the change in the vorticity term in units of $`H^2`$ is exactly

```math
-\frac{N^2}{2H^2}\big(\sqrt{1+A^2}-1\big),
```

using the elementary period average of $`(1+A^2\sin^2 t)^{-1}`$, namely $`1/\sqrt{1+A^2}`$ by tangent substitution. The expansion terms are bounded, so the shear term compensates this leading divergence.

## Macroscopic domains

Uniformly in $`x`$, $`\zeta=O(N^{-1})`$ from the finite Fourier primitive. Integrate the last term of $`d`$ by parts using $`w'/\gamma=(\operatorname{arsinh} w)'`$ to obtain

```math
\langle d\rangle=
 \langle w^2(1-r\gamma-\zeta^2)+2r w\operatorname{arsinh}w\rangle
 -\frac{2}{H^2 L}[s\operatorname{arsinh}w]_{\rm left}^{\rm right}.
```

For any fixed interval write $`r_D=\langle r\rangle`$ and use a subscript $`p`$ for a uniform fast-phase average with $`w=A\sin t`$. Then

```math
\begin{aligned}
 a_D&=(r_D\langle\gamma\rangle_p+3)/2,\\
 b_D&=(r_D\langle\gamma^2\rangle_p+\langle\gamma\rangle_p+2\langle1/\gamma\rangle_p)/2,\\
 \Delta Q/H^2&=\langle w^2\rangle_p+
 r_D\langle2w\operatorname{arsinh}w-w^2\gamma\rangle_p
 +\tfrac23(b_D^2-a_D^2)+O((1+L^{-1})/N).
 \end{aligned}
```

For the error bound, each zero-mean periodic fast function has a bounded primitive, so integration by parts against the fixed smooth $`r`$ costs $`O((1+L^{-1})/N)`$, including the boundary term. This gives the limiting answer also for $`NL\to\infty`$, allowing $`r_D`$ to vary.

The leading expression is strictly positive. Pointwise $`w\operatorname{arsinh}w\ge w^2/\gamma`$ by integration, and $`2/\gamma-\gamma>0`$ here. Moreover $`2(b_D-a_D)`$ is the phase average of $`(\gamma-1)(r_D\gamma+1-2/\gamma)\ge0`$. For the whole box $`r_D=3`$, giving 0.15181231. This result retains both expansion and shear. A vorticity-only prediction diverges in the opposite direction.

## Resolving the wavelength

Take a cube centered at $`x_0=\pi/2`$ with $`L=c/N`$. Write $`x=x_0+ct/(2N)`$ and let $`\langle\,\cdot\,\rangle_t`$ denote the normalized average on $`[-1,1]`$. Then $`w=A\cos(ct/2)`$ and

```math
s=-H^2 r(x) A\cos(Nx)/N+O(N^{-2}).
```

This estimate follows by replacing $`1/(N\pm i)`$ by $`1/N`$ in the finite primitive. After this change of variables the estimate holds also for a first $`c`$ derivative uniformly on compact $`c`$ intervals, since each phase derivative is bounded there. Similarly $`r(x)=2+O(1/N)`$ in the same norm. Put $`g=\sqrt{1+A^2\cos^2(ct/2)}`$, $`G=41/40`$ and

```math
a_*(g)=g+3/2,\quad b_*(g)=g^2+g/2+1/g,\quad
 D(g)=(g^2-1)(1-2g)+4(G^2-g^2)/g.
```

Consequently $`\Delta Q/H^2=F(c)+O(1/N)`$ including one derivative, where

```math
F(c)=\langle D(g)\rangle_t+
 \tfrac23\left(\langle b_*(g)\rangle_t^2-\langle a_*(g)\rangle_t^2\right).
```

The second term in $`D(g)`$ comes from the product of the small off-diagonal curvature and the large velocity derivative. Dropping that curvature would change the limit.

At $`c=0`$ this formula gives $`-14610213/2151680000<0`$. At $`c=\pi`$ the fast functions complete a full period in their squared phase and the answer is the positive macroscopic result with $`r_D=2`$ (integrate the derivative term by parts, since $`w=0`$ at both ends). There is **exactly one** zero between them. Indeed $`g`$ decreases in $`c`$ for $`0<c<\pi`$, except at $`t=0`$. Its coefficient in the derivative under the average is

```math
D'(g)+\tfrac43\left(\langle b_*\rangle_t b_*'(g)-\langle a_*\rangle_t a_*'(g)\right)<0.
```

On $`[1,G]`$, $`D'(g)=2g-6g^2-2-4G^2/g^2\le-10`$, $`0<b_*'<1.61`$, $`b_*<2.54`$ and $`a_*'=1`$. This proves strict positivity of $`F'(c)`$ in the open interval. Uniform convergence away from the zero and uniform derivative convergence near it give a unique zero of the finite-$`N`$ expression on this range for large $`N`$, displaced by $`O(1/N)`$ in $`c`$. This proves the law for $`L_{\rm crit}`$. In units of the minimum smoothing length the limiting critical side is $`c_*/(2\pi)`$.

### Rational enclosure

[normal.py](normal.py) checks the sign at both stated rational endpoints. Put $`y=A^2\cos^2(ct/2)`$ and expand $`(1+y)^{\pm1/2}`$ through degree 16. Absolute binomial coefficients are at most one and the tail is bounded by $`(A^2)^{17}/(1-A^2)<10^{-21}`$. For $`0\le k\le17`$ use

```math
\langle y^k\rangle_t=(A^2/4)^k\left[
 \binom{2k}{k}+2\sum_{j=1}^k\binom{2k}{k-j}\operatorname{sinc}(jc)\right].
```

This follows by expanding the cosine power in exponentials. For sinc sum terms through degree 100 in its even Taylor series. The first omitted term is less than $`10^{-45}`$ at these arguments, with decreasing subsequent terms. The scaled positive moment weights sum to $`(A^2)^k\le1`$, so each of the four integrated square root or reciprocal expressions, also with a factor $`y`$, is within $`2\times10^{-21}`$. Substitution in $`F`$ costs less than $`10^{-18}`$ total, since both averaged expansions are below three. All truncated operations use fractions. The computed values at the two ends are respectively below $`-10^{-13}`$ and above $`+10^{-13}`$.

### Finite examples

The table gives $`\Delta Q/H^2`$. Every column uses the same CMB-normal coarse observers throughout the stated plateau. The last two domains have fixed side. The first three have side proportional to the vortical wavelength.

| Frequency | $`\pi/(16N)`$ | $`\pi/(4N)`$ | $`2\pi/N`$ | $`\pi/4`$ | $`2\pi`$ |
|---:|---:|---:|---:|---:|---:|
| 13 | −.006140 | .003350 | .096925 | .111793 | .151813 |
| 49 | −.006140 | .003343 | .096924 | .100563 | .151812 |
| 193 | −.006140 | .003343 | .096949 | .101967 | .151812 |
| 385 | −.006140 | .003343 | .096950 | .102216 | .151812 |

For example the last full box has expansion, shear and vorticity changes $`-0.0310,+57185.7538,-57185.5710`$. [The output](output.txt) gives six frequencies, with two panel quadrature orders, checks against direct four-dimensional tensors up to $`N=97`$, and the exact full-period vorticity check at all six. The sign and scale statements above concern this specified relativistic family. A non-universal result follows even with zero tilt at all coarse scales.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
