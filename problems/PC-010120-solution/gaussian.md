# A Gaussian position measurement and a smooth frequency cycle

Here is a third construction for [PC-10120](proof.md). It uses one oscillator initially in the ground state. It needs neither a special subset of the spectrum nor control of individual transitions. I also give a sharp bound within the single-step linear dynamical model and explain what changes with a second step.

## 1. Exactly constant work from the first cycle

Use oscillator units $`[x,p]=i`$, $`H_0=(x^2+p^2)/2`$. Measure position at finite resolution $`s>0`$ with the continuous bare instrument

```math
M_y=(2\pi s^2)^{-1/4}\exp[-(x-y)^2/(4s^2)],\qquad
 B(\rho)=\int_{\mathbb R}M_y\rho M_y\,dy .
```

Every $`M_y`$ is bounded and positive, and $`\int M_y^2dy=I`$ weakly by the spectral theorem. Integration on the two position arguments gives the multiplier $`\exp[-(x-x')^2/(8s^2)]`$. Equivalently $`B`$ is the average of $`e^{i b x}\rho e^{-i b x}`$ for a real centered normal $`b`$ of variance $`\eta=1/(4s^2)`$. This equality follows first on finite rank states and extends by trace-norm continuity. The random kick only represents the nonselective channel. No outcome or kick is used by the drive.

Means are unchanged and the symmetrized covariance $`V`$ gains $`D=\operatorname{diag}(0,\eta)`$. The input is $`Q=\eta/2`$, independent of state. Choose the fixed cyclic quadratic drive with Heisenberg transfer matrix

```math
S=\begin{pmatrix}0&a\\-1/a&0\end{pmatrix},\qquad a=(1+\eta)^{-1/2}.
```

A quarter-period at frequency $`1/a`$ between sudden switches from and back to frequency one does this. Section 2 gives an exact *smooth* realization with the same endpoints.

Write $`V_n`$ for the covariance after $`n`$ complete cycles. The means vanish, $`V_0=I/2`$, and

```math
V_{n+1}=S(V_n+D)S^\top,\qquad
 V_n=I/2+nB_*,\qquad B_*=\tfrac{\eta}{2}\operatorname{diag}(a^2,1).
```

Indeed $`S(V_0+D)S^\top-V_0=B_*`$ and $`SB_*S^\top=B_*`$. With $`E_n=\operatorname{tr}(V_n)/2`$ the energy calculation is now exact on **every** cycle.

```math
\boxed{Q=\eta/2,\quad E_{n+1}-E_n=\eta(1+a^2)/4,\quad
 W_{\rm out}=\frac{\eta(1-a^2)}4=\frac{\eta^2}{4(1+\eta)}>0.}
```

For $`s=1/2`$ the three values are $`1/2,3/8,1/8`$ respectively. In physical units multiply energies by $`\hbar\omega_0`$. All stroke energies are finite for every finite cycle. The drive has a fixed finite duration for any fixed choice of resolution.

This state is Gaussian throughout by the kick representation and quadratic evolution. The centered Gaussian position marginal has variance $`(1+n\eta a^2)/2`$, so the probability in any bounded position interval tends to zero. There is no trace-norm recurrent subsequence or normal limiting density operator. The increasing entropy and stored energy are part of the balance. The output is mean energy lost by the system on the drive, including the work of changing the frequency. There is no subtraction for operating an external apparatus in the definition of the problem.

The position instrument also occurs in [Measurement driven single temperature engine](https://arxiv.org/abs/1803.07621), which includes a thermalization stroke. Here the pre-measurement state is the actual output of the preceding drive. No thermalization, resetting, feedback or measurement of energy at intermediate times is used.

## 2. Realization with fixed mass and strictly positive smooth frequency

Write $`R(t)=\left(\begin{smallmatrix}\cos t&\sin t\\-\sin t&\cos t\end{smallmatrix}\right)`$ and $`D_b=\operatorname{diag}(b,1/b)`$. Use $`R(\pi/2)`$ and then realize $`D_a`$ by composing small squeezes. These operations have the required order since $`S=D_a R(\pi/2)`$.

On $`[0,2\pi]`$ let the squared frequency be $`1+\sum_{j=1}^3 c_j f_j(t)`$ with smooth unit-integral bumps of small fixed width in the interior. The Hamiltonian is $`(p^2+\omega(t)^2x^2)/2`$. At zero controls the endpoint is $`I`$. The derivative of its transfer matrix with respect to $`c_j`$ there is

```math
\int f_j(t) R(-t)
 \begin{pmatrix}0&0\\-1&0\end{pmatrix}R(t)\,dt .
```

For bumps centered at $`\pi,\pi/2,\pi/4`$ the three point values are independent in the trace-free real matrices. The first two are opposite off-diagonal elementary directions and the third has nonzero diagonal. Independence persists for sufficiently narrow bumps. The inverse function theorem on $`\mathrm{Sp}(2,\mathbb R)=\mathrm{SL}(2,\mathbb R)`$ gives every matrix sufficiently near $`I`$, keeping the squared frequency strictly positive and identically one near both ends. Choose a finite $`m`$ with $`D_{a^{1/m}}`$ in that neighborhood and repeat this smooth piece $`m`$ times. The same construction realizes $`D_a^{-1}`$.

The classical transfer is exact for the quantum quadratures because the Heisenberg equations close on $`x,p`$. Equivalently, lift the smooth symplectic path from the identity to the metaplectic group. The induced unitary propagator of the real quadratic Hamiltonian preserves Schwartz space, implements these linear equations there and acts on states of finite second moments by the same linear transformation of moments. A sign of the lift has no effect on density matrices. In the ground-state example this can also be seen by evolving each displaced Gaussian in the kick mixture. This establishes a smooth cyclic protocol with the constant positive output above.

## 3. A sharp one-step bound in any finite number of modes

Here is the precise scope. There are $`d`$ modes, one measurement followed by one fixed affine symplectic drive per cycle. At the common endpoint the energy is a strictly positive quadratic form with Hessian $`G>0`$, up to a linear term removed by translating the origin and an irrelevant constant. The measurement leaves means unchanged and adds a fixed nonzero covariance $`D\ge0`$ each time. Gaussian unsharp measurements of a quadrature and their nonselective independent products have this property. No Gaussian assumption on the initial state is needed, only finite second moments. The input $`Q=\operatorname{tr}(GD)/2`$ is constant.

Let $`\bar W`$ denote limiting Cesàro output per cycle. Then, allowing $`-\infty`$,

```math
\boxed{\frac{\bar W}{Q}<1-\frac1{2d},\qquad
 \sup\frac{\bar W}{Q}=1-\frac1{2d}.}
```

The supremum is unchanged if one requires exactly constant work on every cycle. For one mode Section 1 approaches $`1/2`$ as $`\eta\to\infty`$. These are ratios to back-action energy under the specified accounting.

**Upper bound.** Let $`S`$ be the linear symplectic part. Whatever the displacements, the covariance after $`n`$ cycles is

```math
V_n=S^n V_0(S^n)^\top+\sum_{j=1}^n S^j D(S^j)^\top .
```

Here $`V_0>0`$ by uncertainty for each nonzero quadrature and a conjugate one. If $`S`$ has an eigenvalue outside the unit circle or a nontrivial Jordan block on it, the first term alone costs at least a positive constant times $`n^2`$ eventually, by the Jordan form and norm equivalence. Symplectic reciprocity covers eigenvalues inside the circle as well. Since total output through $`n`$ cycles is $`nQ+E_0-E_n`$, the mean output tends to $`-\infty`$. Otherwise $`S`$ is diagonalizable with all eigenvalues on the circle. The means under a constant affine displacement then stay bounded or have a nonzero linear drift, by geometric summation in each eigenspace. Drift again gives $`-\infty`$.

In the bounded case let $`P_\lambda`$ be the spectral projections of $`S`$ for its $`r\le2d`$ distinct phases. They need not be orthogonal. Put $`\|v\|_G^2=v^\dagger Gv`$. For each nonzero real $`v`$,

```math
\lim_{n\to\infty}\frac1n\sum_{j=1}^n\|S^jv\|_G^2
 =\sum_\lambda\|P_\lambda v\|_G^2
 \ge\frac{\|v\|_G^2}{r}.
```

Distinct phase cross terms average to zero. Equality in Cauchy–Schwarz for $`r>1`$ would require all the projected vectors to be identical, impossible for a nonzero vector in distinct eigenspaces. When $`r=1`$ the bound is already stronger. Apply this to any decomposition $`D=\sum vv^\top`$ and use the energy balance.

**Sharpness.** Use identical oscillators, $`G=I`$, and one finite-resolution measurement of $`x_1`$, so $`D=\eta v v^\top`$ with $`v=e_{p_1}`$. Let $`P`$ take successive coordinate vectors in the order

```math
p_1,\ldots,p_d,x_1,\ldots,x_d,-p_1.
```

It is orthogonal symplectic, a cyclic permutation of modes followed by a quarter turn on mode one. Let $`L`$ squeeze mode one by $`\operatorname{diag}(a,1/a)`$ in $`(x_1,p_1)`$, leaving all others unchanged. Take $`0<a<1`$ and $`S=LPL^{-1}`$. Then $`S^{2d}=-I`$, and the squared norms of $`S^jv`$ over one such period are $`1`$ once, $`a^4`$ once and $`a^2`$ the other $`2d-2`$ times. Thus the unextracted fraction is

```math
\frac{1+(2d-2)a^2+a^4}{2d}.
```

Take $`a`$ arbitrarily small at fixed input. Section 2 implements each single-mode squeeze. Idle oscillators can rotate by full periods during the squeeze pieces. For $`P`$, in complex coordinates $`x+i p`$ it is unitary. Choose a nonnegative Hermitian matrix $`K`$ with $`e^{-iK}=P`$ in these coordinates by choosing eigenangles modulo $`2\pi`$. The passive quadratic Hamiltonian with one-particle matrix $`I+f(t)K`$ for a smooth interior nonnegative unit-integral pulse on $`[0,2\pi]`$ implements it, including identical oscillator endpoints.

To have constant work from the start define $`\mathcal M X=SXS^\top`$, $`r=2d`$, $`D_j=\mathcal M^jD`$, $`B=r^{-1}\sum_{j=1}^rD_j`$. Take zero means and

```math
V_0=\frac1r\sum_{j=1}^{r}(r-j)D_j+cLL^\top,\qquad c\ge1/2.
```

The second term is an invariant squeezed thermal covariance. The first is positive semidefinite and can be added by a Gaussian mixture of displacements in the initial preparation. Since $`D_{r+1}=D_1`$, telescoping gives $`(I-\mathcal M)V_0=D_1-B`$. Hence $`V_n=V_0+nB`$, as required, without any preparation repeated during operation.

## 4. Why the number of steps matters

Two steps can approach output equal to the entire input even on one mode. At both measurement times take the same endpoint $`H_0`$. Measure position first with kick variance $`\eta_1>0`$, drive by $`D_a`$, measure position with variance $`\eta_2>0`$ and drive by $`D_a^{-1}`$. The combined deterministic map is the identity, and each cycle adds $`\operatorname{diag}(0,\eta_1+a^2\eta_2)`$ to the starting covariance. Thus $`Q=(\eta_1+\eta_2)/2`$ and $`W_{\rm out}=(1-a^2)\eta_2/2`$ for all cycles. Taking both $`a`$ and $`\eta_1/\eta_2`$ small approaches unity, the upper bound from nonnegative energy and telescoping. This is net output, with both unitary strokes included. Their individual energy changes may grow without bound in opposite directions. The single-step example in Section 1 has no such cancellation between strokes.

The [integer and rational checks](check.py) verify the single-mode solution at several resolutions, the signed symplectic cycle and constant covariance drift for up to eight modes, and the two-step balance.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
