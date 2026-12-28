# A finite outgoing Wheeler–DeWitt packet under a finiteness-only boundary condition

The packet is selected at large a. Boundedness under backward continuation does not select a particular state at zero size. In particular it does not impose the massless pₙ = 0 condition or establish an interacting analogue. The counterexample concerns only the weaker condition.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9226#issuecomment-8106850597) points to the extra boundary data in [Eq. (38)](https://arxiv.org/abs/1808.02032), [Sec. II.3](https://arxiv.org/abs/1812.08084) and [Eqs. (52)–(55)](https://arxiv.org/abs/2508.08747).

**No.** For any $`H>0`$ take $`m=\sqrt{5}\,H/2`$ and any allowed $`n`$. I construct an exact even solution for which

```math
\lim_{b\to\infty} \frac{K(e^{\pi b})}{e^{\pi b}}=-3H
 \qquad (b\text{ a positive integer}).
 \tag{1}
```

The scale factor is measured in the fixed Planck units of the question. Changing the reference in $`\ln a`$ only moves the indicated sequence.

I use the expanding sign $`p_a<0`$, so outward flux at the large-geometry end is proportional to $`-\operatorname{Im}(\bar\Psi\Psi_a)`$. I will show absence of an incoming radiation component in flux norm, including that the integral of the negative part of the current tends to zero. There is zero flux at the infinite-field ends, even integrated over $`a`$. No data besides finiteness are imposed at $`a=0`$, as in the question. Extra restrictions on the state injected at zero size can change the problem.

## 1. Outgoing end modes

Put $`C=12\pi^2`$, $`B_a=-\partial_\chi^2+(n^2+m^2a^2)\chi^2`$. The exact equation is

```math
(\partial_a^2+A(a))\Psi=0,\qquad A=C^2(H^2a^4-a^2)+C B_a .
```

At large $`a`$ write $`q=(H^2-a^{-2})^{1/2}`$, $`S'=\Omega=Ca^2q`$, $`t=\ln a`$, $`\xi=\sqrt a\,\chi`$ and set

```math
\Psi=a^{-3/4}e^{-iS} f(t,\xi),\qquad
 D=\partial_t+\tfrac12\xi\partial_\xi-\tfrac34.
```

At fixed $`\chi`$ the derivative acts on the envelope as $`D/a`$. After stripping the prefactor and dividing by $`Ca`$, the full differential expression becomes

```math
{\cal L} f=
 \left[
 \frac{a^{-3}}{C}(D-1)D-2iqD-i(2q+\partial_tq)
 -\partial_\xi^2 +m^2\xi^2+n^2 a^{-2}\xi^2
 \right] f .
 \tag{2}
```

Its leading part is $`2H(\mathcal H-i\partial_t)`$ with $`p=-i\partial_\xi`$ and

```math
\mathcal H=\frac{(p+H\xi/2)^2+\beta^2\xi^2}{2H},
 \qquad \beta^2=m^2-H^2/4.
```

Here $`\beta=H`$. Let $`h_j`$ be the normalized Hermite function of frequency $`\beta`$, with $`h_2=(2\beta\xi^2-1)h_0/\sqrt2`$. Then $`u_j=e^{-iH\xi^2/4}h_j`$ has eigenvalue $`\lambda_j=(j+1/2)\beta/H`$.

For $`j=0,2`$ and any finite $`N`$ construct

```math
f_{j,N}=e^{-i\lambda_j t}\sum_{k=0}^N a^{-k}u_{j,k},\qquad u_{j,0}=u_j.
```

At order $`k>0`$ cancel the known source from earlier orders of (2) by inverting $`2H(\mathcal H-\lambda_j+ik)`$. All sources are finite linear combinations of the chirped Hermite functions, by polynomial multiplication and differentiation. The imaginary shift makes this inversion nonsingular, and $`u_{j,1}=0`$. The remaining $`\mathcal L f_{j,N}`$ is $`O(a^{-N-1})`$ in every Schwartz seminorm, by Taylor expansion of the smooth coefficients of (2).

Take $`f_N=f_{0,N}+f_{2,N}/\sqrt2`$ and denote the corresponding approximate solution by $`\Psi_N`$. Its residual $`R_N=(\partial_a^2+A)\Psi_N`$ satisfies

```math
\|B_a^r R_N\|_{L^2_\chi}=O_r(a^{r-N-1}),\qquad r=0,1,\ldots .
 \tag{3}
```

Indeed the prefactor, division reversal and integration norm give $`a^{-3/4}Ca\, a^{-1/4}=C`$, and $`B_a`$ in the scaled variable is $`a[-\partial_\xi^2+(m^2+n^2/a^2)\xi^2]`$.

## 2. From end asymptotics to a global solution

The next step ensures that the packet is realized by the full equation. On $`a\ge a_*`$ sufficiently large, $`A\ge c a^4`$ and $`A'\ge0`$ in quadratic form. Write

```math
E(w)^2=\|w'\|_2^2+\langle w,A w\rangle,\qquad w'=\partial_a w .
```

For $`w''+Aw=F`$, differentiation gives $`(E^2)'=2\operatorname{Re}\langle w',F\rangle+\langle w,A'w\rangle`$. Thus with **backward** evolution from $`T`$ one has

```math
E(w)(a)\le E(w)(T)+\int_a^T\|F(s)\|_2\,ds .
 \tag{4}
```

Solve with $`F=-R_N`$ and zero data at $`T`$. Equation (4), applied also to differences, gives a limit $`w_N`$ as $`T\to\infty`$ in energy for $`N\ge1`$, with $`E(w_N)=O(a^{-N})`$. Then $`\Psi=\Psi_N+w_N`$ is exact. It is the same solution for every $`N\ge1`$. Indeed, the difference of the two approximate packets starts at $`k\ge2`$, with energy $`O(a^{1-k})`$, and the exact difference is homogeneous with energy tending to zero. Apply (4).

Here are details giving the stronger local and end control needed for curvature and the field boundary.

* On finite intervals smooth rapidly decreasing data and forces admit evolution in every oscillator norm. One construction projects on the first $`J`$ eigenstates of $`B_*=-\partial_\chi^2+\chi^2`$ and adds a fixed positive constant to $`A`$ in the energy on the interval so that it dominates $`B_*`$. The compensating source is bounded by the energy. In the estimate for $`B_*^r w`$, the commutator $`[B_*^r,A]B_*^{-r}`$ is bounded uniformly in $`J`$ because $`A`$ connects levels at most two apart, its entries grow at most linearly, and neighboring eigenvalue powers differ by $`O((1+j)^{r-1})`$. The form derivative is bounded by a constant times the shifted form. Gronwall's inequality thus bounds every fixed order on the interval. Higher orders control the discarded tails in lower norms by inverse powers of the cutoff, giving convergence by the same inhomogeneous estimate. This works across the turning region and down to zero since $`n>0`$.
* At the expanding end put $`M=B_a^r`$. Then $`\|M'M^{-1}\|=O_r(a^{-1})`$, $`\|M''M^{-1}\|=O_r(a^{-2})`$. To see this, expand differentiated products in the oscillator basis of instantaneous frequency $`\omega=\sqrt{n^2+m^2a^2}`$. Each differentiated factor $`B_a'`$ or $`B_a''`$ has bandwidth two and entries bounded by $`O(\omega(1+j)/a)`$ or $`O(\omega(1+j)/a^2)`$, since $`\chi^2`$ has entries $`O((1+j)/\omega)`$. The fixed number of neighboring level shifts leaves bounded ratios after division by $`M`$. As $`M`$ commutes with $`A`$, the equation for $`v=Mw`$ has source $`MF+2M'w'+M''w`$, bounded in norm by $`\|MF\|+c_r E(v)/a`$ using $`Mw'=v'-M'w`$. Backward Gronwall in (4) for zero terminal data hence gives

```math
E(v)(a)\le\int_a^T(s/a)^{c_r}\|B_s^r R_N(s)\|\,ds
             =O_r(a^{r-N})\qquad (N>r+c_r).
```

The tail of this same integral controls differences as $`T\to\infty`$.

Thus for any fixed number of weighted derivatives one can take $`N`$ as large as needed on the **same exact solution**. Rescaling $`\chi`$ to $`\xi`$ costs only powers of $`a`$. Oscillator norms control polynomial weights and derivatives by the ladder identities and one-dimensional Sobolev embedding. Consequently the exact $`f`$ has

```math
f(t,\xi)=f_0(t,\xi)+O(a^{-2}),\qquad
 f_0=e^{-i\lambda_0 t}u_0+2^{-1/2}e^{-i\lambda_2 t}u_2 ,
 \tag{5}
```

in every fixed Schwartz seminorm, also after one $`\partial_t`$ (even the derivative of the removed phase costs only a polynomial). Evenness follows from parity of all data and uniqueness. On $`[0,a_*]`$ use the finite-interval result to extend smoothly. In particular the wave is bounded everywhere, decays uniformly as $`|\chi|\to\infty`$, and is $`O(a^{-3/4})`$ uniformly in $`\chi`$ at the expanding end.

## 3. Flux and local curvature

By (5), $`\|\Psi\|_2=O(a^{-1})`$ and $`\|\Psi_a+i\Omega\Psi\|_2=O(a^{-2})`$. The incoming radiation test $`\|\Omega^{-1/2}(\Psi_a+i\Omega\Psi)\|_2`$ tends to zero. The test also holds with instantaneous frequency $`\sqrt A`$ since

```math
\|(\sqrt A-\Omega)\Psi\|_2
 \le C\|B_a\Psi\|_2/\Omega=O(a^{-2}).
```

In $`L^1_\chi`$ the outward current differs from the nonnegative $`\Omega|\Psi|^2`$ by $`O(a^{-3})`$ by Cauchy-Schwarz. Its integral tends to $`CH(1+1/2)>0`$. The field current is proportional to $`\operatorname{Im}(\bar\Psi\partial_\chi\Psi)`$ and on the large end is bounded by $`c_M a^{-1}(1+\sqrt a|\chi|)^{-M}`$ for all $`M`$. This and finite-interval decay give zero integrated flux through either infinite-field side. These are boundary conditions, with no restriction on pointwise interference currents in the interior.

Finally the leading packet is

```math
f_0=e^{-i\lambda_0 t}u_0(\xi)
 \left[1+e^{-2it}(\beta\xi^2-1/2)\right].
```

Its modulus at zero is bounded away from zero. At $`t=\pi b`$ the bracket is $`1/2+\beta\xi^2`$. Since the packet is even, $`K/a=-\operatorname{Re}(f_{\xi\xi}/f)_{\xi=0}`$. The Gaussian contributes $`\beta`$, the bracket contributes $`-4\beta`$ and the chirp contributes zero. Equation (5) now proves (1), including strict failure at sufficiently large **finite** $`a`$. The cause is coherent interference of two outgoing excitations.

The script checks (2) through sixth inverse order for $`H=1,n=2`$ and evaluates the resulting finite jets. The existence and sign conclusions use the estimates above, independently of numerical truncation.

## Context

[Vilenkin and Yamada](https://arxiv.org/abs/1808.02032) discuss the perturbative tunneling prescription and [their backreaction analysis](https://arxiv.org/abs/1812.08084) includes the massless conformal case. See also [the nonminimal-coupling analysis](https://arxiv.org/abs/1903.11736) and [the later discussion around Eqs. (51)–(52)](https://arxiv.org/pdf/2508.08747). I use the finite one-harmonic problem in the question. Neither a small-field ansatz nor a Euclidean vacuum condition at zero size is imposed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
