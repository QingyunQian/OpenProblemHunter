# The one-point function with a complex circular Jacobi impurity

Write $`\delta=a+ib`$ with $`a>-1/2`$, and $`c=\beta/4>0`$. Use the angle convention of the problem. Extend periodically from $`0<\theta<2\pi`$ the probability density

```math
h(\theta)=C(2\sin(\theta/2))^{2a}\exp(b(\theta-\pi)),\qquad
 C=\frac{|\Gamma(1+\delta)|^2}{2\pi\Gamma(1+2a)}.
```

Indeed the argument of $`1-e^{-i\theta}`$ is $`(\pi-\theta)/2`$ on this interval. The sign of $`b`$ matters.

## Result

Use the unwrapped entrance solution of

```math
d\alpha_\lambda=\{c\lambda e^{cu}+d(\alpha_\lambda)\}\,du+
 (\cos\alpha_\lambda-1)\,dB_1+\sin\alpha_\lambda\,dB_2,\qquad
 d(x)=-a\sin x-b(1-\cos x),\qquad \alpha_\lambda(-\infty)=0
```

with independent standard two-sided Brownian drivers. For every nonzero real $`\lambda`$ the intensity is smooth locally and given by

```math
\boxed{\displaystyle
 \rho_{\beta,\delta}(\lambda)=\mathbb E h(\alpha_\lambda(0))
 =\frac{1}{2\pi}+\frac{1}{\pi}\operatorname{Re}
 \sum_{k\ge1}\frac{(-\bar\delta)_k}{(1+\delta)_k}
 \mathbb E e^{ik\alpha_\lambda(0)} .}
```

Here $`(z)_k`$ is rising. The **averaged** series converges absolutely, locally uniformly off zero, also for negative $`a`$. Equivalently use positive arguments on both sides, replacing $`\delta`$ by $`\bar\delta`$ on the negative side.

There is no atom at zero. The limits from right and left, respectively, are

```math
(0,0)\quad(a>0),\qquad
 (+\infty,+\infty)\quad(-1/2<a<0),\qquad
 (Ce^{-b\pi},Ce^{b\pi})\quad(a=0).
```

For a value at every point take the symmetric interval derivative of the mean measure. At zero this is the common extended value in the first two cases and $`C\cosh(b\pi)`$ in the third. Use these values for $`h(0)`$ as well. When $`a=0`$ and $`b\ne0`$ the ordinary two-sided derivative of the cumulative mean at zero does not exist. A density as a Radon–Nikodym derivative is free to choose its value at that singleton.

**Additional theorem.** The [origin analysis](origin.md) gives explicit one-sided equivalents, including the singular case, and the first signed correction when $`a+\beta/2>0`$. In the notation below, with $`k=\beta/2`$ and $`\sigma=\pm1`$, as $`x\downarrow0`$ the equivalent for the full parameter range is

```math
\rho_{\beta,\delta}(\sigma x)\sim
 C e^{-\sigma\pi b}\,k^{2a}
 \frac{\Gamma(1+k)}{\Gamma(1+2a+k)}x^{2a}.
```

When $`a+k>0`$, the ratio to this equivalent is $`1+\sigma kb x/(a+k)+o(x)`$.

## 1. From phase to signed mean count

We use Li and Valkó, [arXiv:2108.11039](https://arxiv.org/pdf/2108.11039), Definition 4, (26), and the representation in the proof of Theorem 18, specifically (75) in logarithmic time. It gives a phase continuous in the spectral parameter, zero for parameter zero. The points are the intersections of $`\alpha_\lambda(0)`$ with $`\Theta+2\pi\mathbb Z`$, for an independent angle with law $`h(\theta)d\theta`$. In particular a fixed spectral parameter almost surely does not hit a level. We use real time $`u\le0`$ here, extending to later finite times by the SDE as needed.

For clarity we establish order and scaling for these parameters. Subtract two solutions on the same noise with $`\lambda_2\ge\lambda_1`$. The difference solves a linear equation with additive drift $`c(\lambda_2-\lambda_1)e^{cu}`$. Its homogeneous propagator from $`s`$ to $`t`$ is

```math
J_{s,t}=\exp\left\{\int_s^t(A-\tfrac12|D|^2)\,du+\int_s^t D\cdot dB\right\}.
```

Here $`A,D`$ are divided differences of $`d`$ and of the vector of noise coefficients, with derivatives at coincidence. They are bounded, and as $`u\to-\infty`$ they tend to $`-a,(0,1)`$ almost surely. For fixed $`t`$, the stochastic integral from $`-n`$ to $`t`$, divided by $`n`$, tends to zero almost surely by the exponential martingale bound for bounded integrands and Borel–Cantelli. Thus $`n^{-1}\log J_{-n,t}\to -a-1/2<0`$. In variation of constants the initial term vanishes. The difference at $`t`$ is

```math
c(\lambda_2-\lambda_1)\int_{-\infty}^t J_{s,t}e^{cs}\,ds
```

for unequal parameters, strictly positive by the contribution of any final interval. For equal parameters the initial term alone gives uniqueness. Rational parameters and continuity give strict order at time zero for the whole family. For fixed positive $`\lambda`$ the phase is nonnegative at all times by comparison with zero at rational times. Translation of time and stationarity of Brownian increments now give

```math
\alpha_\lambda(t)\ \stackrel{\rm law}{=}\ \alpha_{\lambda e^{ct}}(0).
```

For example one may couple the translated entrance solutions on the shifted two-sided noise and apply the same uniqueness argument. Reflection of the SDE sends $`(\lambda,b)`$ to $`(-\lambda,-b)`$, with $`B_1`$ reflected.

Let $`H(x)=\int_0^x h(y)\,dy`$ using the periodic extension, so $`H(x+2\pi)=H(x)+1`$. Conditioning on the phase and counting all levels traversed from zero gives the mean number in $`(0,\lambda]`$ for positive $`\lambda`$, or minus the mean in $`(\lambda,0]`$ for negative $`\lambda`$, as

```math
M(\lambda)=\mathbb E H(\alpha_\lambda(0)).
```

The identity initially allows infinite one-sided expectations. We next justify finiteness and passage through the entrance.

## 2. A bound on complete turns

Take $`\lambda>0`$, $`s=\lambda e^{ct}`$ and $`0<q<\min(1,1+2a)`$. Put $`A_0(x)=1-\cos x`$. Choose $`r\in(0,\pi)`$ so that

```math
d(x)+(q-1)A_0(x)/x<0\qquad (0<x<r).
```

This follows by expansion with linear coefficient $`(q-1-2a)/2`$. Take smooth nonnegative cutoffs $`\chi,\psi\le1`$ with $`\chi`$ nondecreasing from zero on $`[0,1]`$ to one on $`[2,\infty)`$ and $`\psi`$ nonincreasing from one on $`[0,r/2]`$ to zero on $`[r,\infty)`$. Extend $`g_s(x)=x^{q-1}\chi(x/s)\psi(x)`$ from $`(0,2\pi)`$ periodically, and put $`V_s(x)=\int_0^x g_s(y)\,dy`$.

For $`x\ge0`$, $`\partial_s V_s(x)\le0`$. With $`s<r/8`$, on the whole positive half-line,

```math
(\partial_t+(cs+d)\partial_x+A_0\partial_x^2)V_s\le C_1s^q.
```

Indeed $`cs\,g_s\le cs^q`$. In $`d g_s+A_0g'_s`$ the power and $`\psi'`$ terms together with the drift are nonpositive. The remaining derivative of $`\chi`$ is supported on $`[s,2s]`$ modulo $`2\pi`$ and contributes at most a constant times $`s^2s^{q-1}/s`$.

Apply Itô on $`[-n,t]`$ with the initial event $`\{\alpha_\lambda(-n)\le1\}`$ multiplying the identity. The stochastic integral is mean zero even with this multiplier, as the integrand on each fixed interval is bounded. The initial contribution is bounded by $`\alpha_\lambda(-n)^q/q`$ on that event and converges to zero in expectation by bounded convergence. Fatou at the final time gives

```math
\mathbb E V_s(\alpha_\lambda(t))\le C_1s^q/(cq).
```

Each completed turn contributes at least $`\int_{r/4}^{r/2}x^{q-1}\,dx>0`$. Hence the expected number of completed turns is finite and tends to zero as $`t\to-\infty`$. The remaining fractional contribution to $`H`$ is bounded by one and tends to zero by continuity at zero and the entrance condition. We have proved $`\mathbb E H(\alpha_\lambda(t))\to0`$. Also $`\mathbb E|\alpha_\lambda(t)|<\infty`$ first at sufficiently early times and then at every finite time by bounded coefficients on finite time intervals. Reflection gives the assertions on the other side.

## 3. The cancellation

The key identity off $`2\pi\mathbb Z`$ is

```math
h'/h=a\cot(x/2)+b,\qquad d h+A_0 h'=0.
```

Thus the primitive is harmonic for the unforced phase generator. To justify this at an unbounded impurity or a jump, replace $`h`$ by
$`h_\epsilon(x)=h(x)\chi(\operatorname{dist}(x,2\pi\mathbb Z)/\epsilon)`$,
zero at multiples, and integrate from zero to obtain $`H_\epsilon`$. This is smooth for small $`\epsilon`$. The only generator error has uniform bound

```math
\|d h_\epsilon+A_0 h_\epsilon'\|_\infty
 \le C_2\epsilon^{2+2a-1}\longrightarrow0.
```

On a fixed interval $`[t,0]`$ apply Itô to $`H_\epsilon(\alpha_\lambda)`$ and take expectations. The martingale has bounded integrand for fixed cutoff, and endpoint values are dominated by $`|H(\alpha_\lambda)|`$. Let $`\epsilon\downarrow0`$ first. Monotone convergence for the drive term (after fixing its sign) yields

```math
M(\lambda)-\mathbb E H(\alpha_\lambda(t))
 =\int_t^0 c\lambda e^{cu}\mathbb E h(\alpha_\lambda(u))\,du.
```

For this step the cutoff limit sets the value at multiples to zero. They are null events at each nonzero parameter by the next paragraph. Time translation, substitution $`z=\lambda e^{cu}`$ and then the entrance bound give

```math
M(\lambda)=\int_0^\lambda \mathbb E h(\alpha_z(0))\,dz .
```

This proves local integrability even at a divergent impurity. There is no interchange of a singular Fourier expansion and a stochastic derivative.

## 4. Pointwise identification and series

For a fixed nonzero parameter the time-dependent law of the phase modulo $`2\pi`$ has a smooth density in time and angle at every finite time. Here are the details for the degenerate point. On the space-time cylinder the measure $`du\,\mathcal L(\alpha_\lambda(u)\bmod 2\pi)`$ satisfies the adjoint equation for $`\partial_u+(c\lambda e^{cu}+d)\partial_x+A_0\partial_x^2`$ in distributions. The adjoint is a sum of half the squares of $`(\cos x-1)\partial_x,\sin x\,\partial_x`$, a first-order field and a smooth potential. Its first-order field has time component $`-1`$ and spatial component $`-c\lambda e^{cu}`$ at zero since $`A_0'(0)=d(0)=0`$. Away from zero the fields span, and at zero the bracket with $`\sin x\,\partial_x`$ gives a nonzero spatial direction. Hörmander's sum-of-squares theorem with drift (Acta Math. 119, 1967, Theorem 1.1) gives smoothness of the distribution. Weak continuity of the laws identifies the resulting slices at every time. One can use the continued diffusion to place the terminal time in the interior.

Using parameters $`+1,-1`$ and time translation, the phase density is therefore smooth with all angular derivatives bounded locally uniformly on compact spectral subintervals off zero. Integration against the $`L^1`$ weight gives the claimed smooth representative. As $`\lambda\to0^\pm`$ the unwrapped phase tends to zero from the corresponding side, by continuity and strict order. Bounded convergence for $`a\ge0`$ and Fatou for $`a<0`$ give the limits stated above. The integrated identity gives the corresponding interval derivatives.

Finally set $`C_k=\int_0^{2\pi}h(x)e^{-ikx}\,dx`$. Integrate the derivative of $`(1-e^{ix})h(x)`$ against $`e^{-ikx}`$, whose boundary term vanishes because $`1+2a>0`$. The identity in Section 3 gives $`(k+\delta)C_k=(k-1-\bar\delta)C_{k-1}`$ with $`C_0=1`$. Expand the **smooth phase density** in Fourier series and integrate against $`h`$. Its coefficients decay faster than any inverse power locally uniformly off zero, whereas $`|C_k|\le1`$. This gives exactly the series displayed above. At zero a Poisson (Abel) smoothing of $`h`$ gives the stated symmetric value, by the approximate identity property and symmetry, or divergence by positivity when $`a<0`$.

For $`\delta=1,\ \beta=2`$, for instance, $`q_1=\mathbb E e^{i\alpha_\lambda(0)}`$ obeys $`\lambda q_1'=2(1-q_1)+i\lambda q_1`$ by Itô and scaling. The bounded solution is $`2\int_0^1 t e^{i\lambda(1-t)}dt`$. The intensity reduces to $`(1-(\sin(\lambda/2)/(\lambda/2))^2)/(2\pi)`$, fixing the spectral normalization.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
