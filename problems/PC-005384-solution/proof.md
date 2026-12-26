# Charged Case 2 in four dimensions

I take the Reissner–Nordström–de Sitter alternative in the question and use the fixed-latitude variation of [Sec. 5.2 and Appendix C](https://arxiv.org/pdf/2607.29662v3). In particular the embedding angle is fixed throughout the variational problem. If it were free in the bulk, a constant nonequatorial angle would in general fail its own Euler equation already at zero charge.

Write $`f=1-2M/r+Q^2/r^2-r^2/L^2`$ and $`H=r^2f`$. Let $`r_-<h<c`$ be the simple positive inner, event and cosmological roots. Set $`R=h+\epsilon<c`$ and


```math
b-2b^3/L^2=M,\quad r_-<b<h,\qquad
\alpha=\frac{\sqrt{-H(b)(1-6b^2/L^2)}}{b^2}.
```


Then for a finite intercept $`T_0`$ the answer is


```math
C_s=\mathcal R\,(T-T_0)+O((1+T)e^{-2\alpha T}),\qquad
\mathcal R=\frac{\Omega_1\sin\theta_0}{G_N}(R^2-b^2),\qquad \Omega_1=2\pi .
```


The rate is independent of charge at fixed $`M,L`$ and fixed absolute cutoff radius in the common static patch. At fixed coordinate gap $`\epsilon`$ it decreases strictly with $`Q^2`$ because $`dh/d(Q^2)=-1/H'(h)<0`$. The approach exponent depends on charge even at fixed $`R`$.

## Branch and horizon crossing

The only effect of charge on $`H`$ is an additive constant. Its derivative has exactly two positive zeros, one between $`r_-`$ and $`h`$, the other between $`h`$ and $`c`$ by Rolle's theorem and the cubic's sign changes. Both zeros are simple. The first is $`b`$, a strict minimum with $`a=H''(b)/2=1-6b^2/L^2>0`$. This gives a unique critical radius separated from the Cauchy horizon.

For the future half let $`s\in(b,h)`$ be the radial turning point and $`P=\sqrt{-H(s)}`$. In ingoing coordinates $`v=t+\rho(r)`$, where $`\rho'=1/f`$, the spacelike area density after removing the constant circle factor is $`r\sqrt{2v'-fv'^2}`$. Its conserved momentum is $`r(1-fv')/\sqrt{2v'-fv'^2}=P`$ on the horizon-regular branch. Thus


```math
F=H(r)-H(s),\qquad
V(r,s)=v'=\frac{1-P/\sqrt F}{f}
=\frac{r^2}{\sqrt F(\sqrt F+P)}.
```


The turning singularity at $`s`$ is integrable and $`F>0`$ through $`R`$ by monotonicity up to $`h`$ and $`H\ge0`$ in the static patch. The last formula is regular at $`h`$. Take the real tortoise primitive through the event horizon with the same logarithmic finite part on both sides, for instance $`\rho(r)=\sum_z [z^2/H'(z)]\log|r-z|`$ over the four roots of $`H`$. Only this horizon is crossed. A change of matching constant shifts finite offsets.

The $`t=0`$ connector inside the black hole is timelike and stationary under the reduced area variation by reflection, or directly by zero Killing momentum. Its two halves reach the bifurcation circle, linking the two reflected tips. The spacelike sheets have $`t(s)=0`$, with the past sheet given by reflection. In the future half


```math
t(r)=\rho(s)-\rho(r)+\int_s^r V(y,s)\,dy,\qquad T=t(R).
```


The logarithmic divergence of $`t`$ at $`h`$ is integrable. In the interior $`t`$ increases from zero and in the exterior decreases to $`T`$, so for the late positive times the widths have the desired sign. The fixed-latitude three-volume density is $`r\sin\theta_0`$. Hence with $`B=2\Omega_1\sin\theta_0/G_N`$ one obtains exactly the Case 2 prescription $`C_s/B=\int_s^R r t(r)\,dr`$.

## Controlling both time and volume

In a fixed small right neighborhood of $`b`$ change variables to $`x=\sqrt{(H(r)-H(b))/a}`$, an analytic coordinate with derivative 1 at $`b`$. Set $`u=x(s)>0`$. Then $`F=a(x^2-u^2)`$. In this neighborhood $`f`$ is strictly negative. Using the first expression for $`V`$ separates a regular term $`1/f`$ and a singular term with measure


```math
\frac{-P}{\sqrt a\,f(r(x))}\,\frac{dr}{dx}
\frac{dx}{\sqrt{x^2-u^2}} .
```


In $`T`$, the integral of the regular term cancels the lower primitive $`\rho(s)`$ exactly. Outside the neighborhood the rationalized expression for $`V`$ is analytic in $`u^2`$ including at $`h`$. The coefficient of the singular measure at $`x=u=0`$ is $`1/\alpha`$. On a fixed small interval ending at $`x_0`$ this yields


```math
T=\alpha^{-1}\log(1/u)+c_T+O(u^2\log(1/u)).
```


For detail, the constant numerator term integrates to $`\operatorname{arcosh}(x_0/u)`$, and the linear term to $`\sqrt{x_0^2-u^2}`$. Higher monomials give a constant plus $`O(u^2\log(1/u))`$ by integration by parts, using

```math
I_j=\frac{x_0^{j-1}\sqrt{x_0^2-u^2}+(j-1)u^2 I_{j-2}}{j},\qquad
I_j=\int_u^{x_0}\frac{x^j\,dx}{\sqrt{x^2-u^2}}\quad (j\ge2).
```

The series and its parameter derivatives converge on choosing $`x_0`$ strictly inside the analytic radius, with log terms separated. Thus the error differentiates to $`O(u\log(1/u))`$ and there is a single late branch near $`b`$ with $`u\sim e^{\alpha(c_T-T)}`$.

For the intercept one can avoid differentiating under a moving singularity. Exchange the order of integration and subtract the proposed slope **before** expansion. The exact difference is


```math
\begin{aligned}
\frac{C_s}{B}-\frac{R^2-b^2}{2}T
&=\frac{b^2-s^2}{2}[\rho(s)-\rho(R)]
-\int_s^R r[\rho(r)-\rho(R)]\,dr\\
&\quad-\frac12\int_s^R(r^2-b^2)V(r,s)\,dr .
\end{aligned}
```


The first line has derivative $`(b^2-s^2)\rho'(s)/2`$ and is finite at $`b`$. In the second, the analytic weight now vanishes at $`x=0`$. Consequently the logarithm at order zero is absent and the error from the finite limit is $`O(u^2\log(1/u))`$ by the same integrals. The limit equals $`-(R^2-b^2)T_0/2`$, giving a convergent formula for $`T_0`$ by simply setting $`s=b`$ on the right. The derivative estimates also give $`dC_s/dT\to\mathcal R`$.

At $`Q=0`$ the inner endpoint becomes zero. The same minimum and formula then give precisely the stated Schwarzschild rate with $`d=3`$, $`r_{\min}=b`$. The quadrature in `check.py` uses the absolute gap specified here. For comparison with cutoffs expressed as a fraction of the static patch, the corresponding absolute gap is that fraction times $`c-h`$. All estimates are for fixed nonextremal data and do not take a joint extremal and late-time limit.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
