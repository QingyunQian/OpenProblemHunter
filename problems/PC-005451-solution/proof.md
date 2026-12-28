# Early-time memory decomposition and longer-lag dip tests in Brownian MCT

The added long-lag calculations separate all three terms. The d = 20 values below −1 are closure artifacts. The previously corrected three-dimensional structured control remains separate.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9267#issuecomment-8107585363) pointed out the longer time scale, radial dominance at high dimension and fixed-d high-density limit.

The negative term comes from feeding a *slowing* second moment through two different time arguments. The positive correction that opposes it is an angular curvature term, with a factor $`6/(d+2)`$. It is possible to measure the two contributions separately without fitting a Gaussian. There is also a third, radial correction. It can reinforce the dip.

I use the overdamped dynamics of [Simple fluctuations in simple glass formers, Eqs. (6)–(9), (14)–(18), (21)](https://arxiv.org/pdf/2408.06933), with diameter and bare diffusivity one. The effect in question is a short-time **excursion**. It need not be the first nonzero Taylor coefficient. I keep the radial cutoff explicit since the uncut hard-core kernel is singular at zero time.

## 1. Exact separation

Let $`M(q,t)=q^2m_s(q,t)`$, $`M_*=M(0,0)`$ with continuous low-$`q`$ interpretation and a radial integration cutoff $`K`$. Use $`y=M_* t`$, $`X=q^2/M_*`$, $`x=k^2/M_*`$ and write $`f(X,y)=\phi_s(q,t)`$, $`C(k,y)=\phi(k,t)`$, with $`C=f`$ evaluated at $`x`$ in the Mari–Kurchan (MK) model. The scaled memory is

```math
m(X,y)=\int dw(k)\,C(k,y)\,\mathbb E_* f(X+x-2\sqrt{Xx}z,y).
```

Here $`z`$ is the cosine between the two wavevectors and the isotropic law is reweighted by $`d z^2`$, of mean one under the original law. The probability measure $`dw`$ is proportional to $`k^{d+1} S(k)c(k)^2 dk`$, with the usual prefactor $`\rho\Omega_d/[d(2\pi)^d]`$ before division by $`M_*`$. For MK it reduces before division to $`\rho v_d kJ_{d/2}(k)^2 dk`$, $`v_d`$ the unit-radius ball volume. The propagation equation is

```math
\dot f+X f+m*\dot f=0,\qquad f(X,0)=1 ,
```

where dots are $`y`$ derivatives and $`*`$ is causal time convolution. The cutoff here is on $`k`$, not a moving sharp edge on the shifted argument.

Write $`f=1-XA+X^2B+\cdots`$, $`m=m_0+Xm_1+\cdots`$. Thus $`A=M_*\langle\Delta r^2\rangle/(2d)`$, $`B=M_*^2\langle\Delta r^4\rangle/[8d(d+2)]`$ and $`\alpha_2=2B/A^2-1`$. Since $`\mathbb E_* z^2=3/(d+2)`$,

```math
\begin{aligned}
m_0&=\int dw\,C f,\\
m_1&=\int dw\,C\left(f_x+\frac{6x}{d+2}f_{xx}\right)
     =-A m_0+R+P,\\
R&=\int dw\,C(f_x+A f),\qquad P=\frac6{d+2}\int dw\,C x f_{xx}.
\end{aligned}
```

All functions inside the integrals have the same lag. Using the coefficient of $`X`$ avoids a factor-of-two ambiguity with a second derivative in $`q`$. With $`\mathcal L h=\dot h+m_0*\dot h`$,

```math
\mathcal L A=1,\qquad \mathcal L B=A+m_1*\dot A .
```

Subtract the equation for $`A^2/2`$, using $`A\mathcal L A=A`$. For $`D=B-A^2/2`$ one obtains the exact identity

```math
\boxed{\displaystyle
\mathcal L D(y)=\int_0^y \dot A(y-s)\left[
 -m_0(s)\{A(s)+A(y-s)-A(y)\} +R(s)+P(s)
 \right] ds.} \tag{1}
```

Solving three scalar linear equations with the same left side and zero initial data gives three additive contributions to $`\alpha_2`$ after multiplication by $`2/A^2`$.

On the usual completely monotone Brownian branch, $`m_0`$ is a nonnegative mixture of exponentials. The inverse with zero data is convolution with $`\dot A`$, which is itself completely monotone: in Laplace variables it is $`1/[p(1+\widetilde m_0(p))]`$. For a finite positive exponential mixture the simple poles interlace the negative memory poles, with positive residues since the denominator has positive derivative between poles. Approximation gives the general result. Thus $`A`$ is increasing and concave and the first term in (1) is nonpositive **also after** applying the inverse. This statement does not require the self correlator to be Gaussian. See [Franosch and Voigtmann](https://arxiv.org/abs/cond-mat/0202238) for complete monotonicity in Brownian MCT.

For a Gaussian in wavevector $`R=0`$ and $`P=6A^2\int dw\,Cx f/(d+2)\ge0`$. This diagnoses the competition. I do not set $`R=0`$ in the calculation, nor assume that $`f_{xx}`$ must have one sign for an arbitrary solution.

## 2. Which term wins?

At fixed finite cutoff, with regular correlators at zero,

```math
f(x,y)=1-xy+(x^2+x)y^2/2+O(y^3),\qquad A(y)=y-y^2/2+O(y^3).
```

Here $`m(X,0)=1`$ for all external $`X`$. The three source brackets in (1) start as $`-s(y-s)`$, zero through quadratic order, and $`6s^2\int x\,dw/(d+2)`$ respectively. Integrating twice gives

```math
\alpha_2(y)=\left(\frac{\int x\,dw}{d+2}-\frac1{12}\right)y^2+O(y^3). \tag{2}
```

Consequently a negative excursion in four dimensions can coexist with a *positive* infinitesimal coefficient. The growing memory amplitude in the denominator of $`x`$, as well as the explicit angular factor, matters.

A stronger short-time limit is available. Take a high-dimensional sequence such that

```math
\epsilon_d=\int (k^2/M_*)\,dw\to0,\qquad
\int(1-C(k,y))dw\to0
```

uniformly for $`y`$ in bounded positive intervals including zero. The second condition follows in MK from $`0\le1-f\le xy`$. For ordinary hard spheres it suffices that $`\int k^2/[M_* S(k)]\,dw\to0`$ by the collective initial slope. These are explicit conditions on the dominant waves, not on the height of a static peak.

For example, in the MK or leading structure-free hard-sphere vertex take $`\rho v_d\asymp d^2`$, $`d\ll K\ll d^2`$, including the $`d^{3/2}`$ scale. This is the density scaling and wave-number range motivated by [Schmid and Schilling](https://arxiv.org/abs/1003.4559). The identity

```math
\int_0^K kJ_\nu^2(k)dk=\tfrac12 K^2[J_\nu'(K)^2+(1-\nu^2/K^2)J_\nu(K)^2]
```

and oscillatory large-order asymptotics for $`\nu/K\to0`$ give $`\sim K/\pi`$. Thus $`M_*\asymp d^2K`$ and $`\epsilon_d\le K^2/M_*\to0`$. This describes a growing radial cutoff and a shrinking physical lag, not a fixed grid extending to infinite dimension.

On this sequence $`m_0=1+o(1)`$ and $`m_1=-A+o(1)`$, uniformly on bounded scaled intervals. The regularity estimate below justifies the second step. Continuity of the scalar Volterra equations (or subtraction and Gronwall) gives

```math
A\to a=1-e^{-y},\qquad
\dot B+B\ \to\ a-a*\dot a=y e^{-y},\qquad B\to y^2 e^{-y}/2 .
```

Consequently

```math
\boxed{\displaystyle\lim\alpha_2(y)=
  \left(\frac{y}{2\sinh(y/2)}\right)^2-1<0\quad(y>0).} \tag{3}
```

The sign follows even with no structure except excluded volume. The fixed-$`y`$ result says nothing about the sign of $`B`$ at later times.

### Regularity needed in (3)

Here are details to make the limit independent of a Gaussian ansatz. In scaled vector coordinates set $`r=\sqrt X`$. Work on $`0\le y\le T`$ and hold the normalized collective correlator fixed in the tagged equation, even when it is the MK solution. Assume the physical monotone branch, with $`0\le C,f\le1`$ nonincreasing in time. The initial slope bounds above use complete monotonicity. Radial derivatives through order four are bounded independently of dimension and the probability weights.

To see this use $`F_j(r,y)=\partial_r^j f(r^2,y)`$, taking the signed radial variable. Bound the supremum over $`r`$ of

```math
\int_0^t (|\partial_y F_j|+r^2|F_j|)\,dy
```

by $`H_j(t)`$, adding one to this quantity for $`j=0`$. The zeroth bound follows by integrating the tagged equation and using total variation at most one and memory at most one. For $`j>0`$, $`F_j`$ has zero initial data. Along the fixed external ray the angular weights do not vary with $`r`$. The $`i`$th derivative of the memory is bounded by a dimension-independent constant times $`H_i`$ for $`i\ge1`$: the shifted radial function is differentiated along a line in a two-dimensional plane. A directional derivative of order $`i`$ is controlled by the supremum of the radial derivative of order $`i`$ for an even radial profile. Indeed subtract the even Taylor polynomial of degree below $`i`$ at zero. Its vector derivative vanishes, and each remaining radial derivative of order $`l\le i`$ is bounded by a constant times $`r^{i-l}`$ times that supremum, canceling the radial chain rule denominators.

Apply $`\partial_r^j`$ to the equation. For a forced equation $`(\partial_y+r^2)u=g`$ with zero data the displayed integral is at most $`3\int|g|`$ by exponential convolution. The differentiated rate contributes only lower orders $`r F_{j-1}`$ and $`F_{j-2}`$, controlled using $`|r|\le1+r^2`$. A memory product of orders $`i,j-i`$ contributes an integral bounded by a constant times $`\int_0^t H_i(s) H_{j-i}(t-s)ds`$. Induction and Gronwall bound each $`H_j`$. Equivalently apply this argument to successive memory substitutions starting with free diffusion: the top memory derivative then uses the previous iterate, giving the same inequality for the maximum up to any finite iteration. Each substitution preserves monotonicity for completely monotone input (the Laplace response is $`1/[p+r^2/(1+\widetilde m)]`$, with the same interlacing argument). Subtracting two iterates in the zeroth estimate gives the Volterra iteration bound by repeated time integration, hence convergence. This also justifies the estimates by smooth approximation, using one further derivative if needed.

Evenness and the fourth derivative bound now give $`f_x=-A+O_T(x)`$ and $`|f_{xx}|\le C_T`$ uniformly, using $`f_x=F_1/(2r)`$ and $`f_{xx}=(rF_2-F_1)/(4r^3)`$ with removable limits at zero. Thus $`R=O_T(\epsilon_d)`$, $`P=O_T(\epsilon_d/(d+2))`$, and the asserted limits follow.

## 3. Why the order of limits matters

In an uncut MK calculation the first term in an expansion in vertex strength is a useful independent check. In this paragraph use physical $`t,k,q`$ and unscaled coefficients $`A_{\rm phys}=\langle\Delta r^2\rangle/(2d)`$, $`B_{\rm phys}=\langle\Delta r^4\rangle/[8d(d+2)]`$. Multiply the whole memory by a bookkeeping factor $`\lambda`$. At zero order $`A_{\rm phys}=t`$ and both propagators are free exponentials. Thus the first term of (1) is zero to first order in $`\lambda`$ because $`A_{\rm phys}`$ is additive at order zero. The radial remainder is also zero at this order. The surviving coefficient is

```math
[\lambda]\alpha_2(t)=\frac{12}{(d+2)t^2}
 \int_0^t(t-s)s^2\int_0^\infty k^2 e^{-2k^2s}\rho v_d k J_{d/2}^2(k)\,dk\,ds .
```

This integral is positive and converges. For fixed $`d`$, the large-$`k`$ Bessel asymptotics give a nonoscillatory weight $`\rho v_d/\pi`$ plus a harmonic and lower powers. The harmonic averages away at leading order after $`k\mapsto k/\sqrt{s}`$. Thus with $`\gamma=\rho v_d/(2\sqrt{2\pi})`$, the inner integral is asymptotic to $`\gamma/(4s^{3/2})`$, and the coefficient is $`\sim 4\gamma\sqrt t/[5(d+2)]`$. This first-iteration calculation illustrates why a cutoff Taylor series cannot be extrapolated to $`K=\infty`$. It does not replace the nonlinear time evolution or assert convergence of a density expansion at arrest.

## 4. Check in the actual coupled equations

I used radial integration with the self correlator propagated to $`2K`$, cubic interpolation in wave number (even continuation at zero, zero grid values beyond $`2K`$), and Gauss–Jacobi quadrature for the angular law. A spline in squared wave number gives the two radial derivatives in (1). The time convolution is evaluated at the midpoint of each step by multiplying previous increments by the memory at the corresponding integer lags, plus half the current increment times the zero-lag kernel. The linear rate term is centered. The three sources in (1) are propagated independently of $`B`$. The discrete product identity uses the mean of the two endpoint $`A`$ values in each step. The code checks that the sum of the three responses agrees with $`2B/A^2-1`$ and tests the small-wave-number expansion of the propagated self correlator.

For MK, density here means $`\rho v_d=2^d\varphi`$. To select a near-arrest comparison, bracket the onset of a nonzero long-time correlator by iterating $`F\mapsto M[F]/(M[F]+q^2)`$ from one with 60 intervals to $`K=60`$ and 24 angular nodes, and 14 bisections in density. This rough selection, with the finite iteration criterion in the code, is not a precision determination of the critical point. Keep the chosen density fixed on refinement. The following values use 60 radial intervals for the memory, 20 angular nodes, and 480 steps to $`y=12`$. These are common early-time comparisons in memory units, **not** optimized minima, and $`\alpha_2`$ is unscaled.

| $`d`$ | density | $`\alpha_2(2)`$ | $`\alpha_2(12)`$ | concavity at 12 | radial | angular |
|---:|---:|---:|---:|---:|---:|---:|
|3|22.1|.0303|.0340|−.1099|.0041|.1398|
|4|31.8|.0209|−.0044|−.1477|.0021|.1412|
|5|42.3|.0101|−.0453|−.1839|−.0011|.1397|
|6|53.4|−.0012|−.0865|−.2177|−.0053|.1366|
|8|77.0|−.0252|−.1709|−.2848|−.0165|.1304|
|12|128.7|−.0696|−.3324|−.4021|−.0465|.1161|
|16|185.2|−.1052|−.4851|−.5035|−.0833|.1017|
|20|245.8|−.1320|−.6277|−.5912|−.1227|.0862|

The change from three to four dimensions at this lag comes mainly from the growing negative term, since even the positive angular term **increases slightly** there. The radial correction becomes appreciable at larger $`d`$. Thus citing the explicit $`1/(d+2)`$ alone would miss the mechanism.

In $`d=3,4,5,8,12,20`$, doubling time resolution with 90 radial intervals and 32 angular nodes at fixed cutoff changes the last-lag total by less than .0003. With $`K=90`$, 90 intervals, 24 angular nodes and 960 steps, compare at the **same physical time** based on the original $`M_*`$. The totals are .03434, −.00319, −.04285, −.16210, −.31089, −.57591. The magnitude is sensitive to the upper limit, while the sign pattern persists. Columns labelled 2 and 12 in [output.txt](output.txt) use the original time reference throughout, while the Taylor coefficient uses the row's own $`M_*`$.

As a structured control take three-dimensional hard spheres at $`\varphi=.51`$, $`\rho=6\varphi/\pi`$. Use the standard Percus–Yevick input, zero outside the unit ball and inside it

```math
c(r)=\frac{-(1+2\varphi)^2(1+\varphi r^3/2)+6\varphi(1+\varphi/2)^2r}{(1-\varphi)^4}.
```

Set $`S(k)=1/[1-\rho c(k)]`$ using its three-dimensional transform. Here $`C(q,0)=1`$. With the bare diffusivity set to one, the collective equation before time rescaling is

```math
\dot C(q,t)+\frac{q^2}{S(q)}C(q,t)+
\int_0^t M_c(q,t-s)\dot C(q,s)\,ds=0 ,
```


```math
M_c(q,t)=\frac{\rho}{2}\int\frac{d^3k}{(2\pi)^3} S(k)S(p)
 \left[\frac{\mathbf q\cdot\mathbf k\,c(k)+\mathbf q\cdot(\mathbf q-\mathbf k)c(p)}{q}\right]^2
 C(k,t) C(p,t),\qquad p=|\mathbf q-\mathbf k|.
```

In particular $`M_c=(q^2/S(q))m_c`$ for the conventional dimensionless memory $`m_c`$ of [Eqs. (3a)–(3d) here](https://arxiv.org/pdf/cond-mat/0406036). The factor of $`S(q)`$ in $`m_c`$ cancels, and the denominator of the **squared vertex** is $`q^2`$, not $`q^4`$. Under $`y=M_*t`$ the inserted memory is $`M_c/M_*`$.

**Correction of 26 December 2026.** The first archive used an extra $`1/q^2`$ in this auxiliary collective memory. Its three HS rows are withdrawn and replaced below. The tagged equation, MK rows and derivations (1)–(3) have no such collective input. As independent checks, the initial self memory divided by $`M_*`$ at zero wave number is one, the collective memory vanishes there, and at $`q=8`$ the table gives $`1488.20178`$ versus $`1488.20180`$ from the projected vertex without interpolation (same radial and angular nodes, a separate 192-point transform of $`c(r)`$).

Use $`K=60`$. At $`y=12`$, 32 angular nodes and 60, 90 and 120 radial intervals give respectively $`-0.08310,-0.06680,-0.06984`$ (240, 480 and 480 time steps). Keeping 120 intervals and increasing to 64 angular nodes and 960 steps gives $`-0.06962`$, from $`-0.36940,-0.00396,+0.30373`$ before rounding. The sign is robust in these tests. The structured liquid can thus already have the negative balance in three dimensions. The high-dimensional shared mechanism does not require that structure.

## Longer-lag checks in MK

The common early lag does not locate the dip. [dips.py](dips.py) repeats the original fixed $N=K=60$, 20-angle discretization with longer histories. The rows below report sampled minima over the indicated intervals, including endpoints.

|d|step|end|location|total|concavity|radial|angular|
|---:|---:|---:|---:|---:|---:|---:|---:|
|3|.2|320|150.2|−.01584|−.46217|+.00354|+.44280|
|3|.1|320|148.7|−.01582|−.46228|+.00357|+.44290|
|4|.2|800|400.6|−.18682|−.67086|−.05600|+.54005|
|4|.1|800|397.7|−.18682|−.67090|−.05600|+.54008|
|20|.25|1200|1200|−1.65354|−.95021|−.82602|+.12269|
|20|2|24000|24000|−1.95379|−.98206|−1.11020|+.13848|

For d = 3,4 the finer runs recover to +.00370 and −.16860 respectively by the final point. The change of the total between the two minima is about −.171. The concavity contribution changes by −.209 and the radial one by −.060, offset by +.097 in angular response. The shape of the correlator as a function of squared wave number therefore matters. For d = 20 both lowest values are **endpoints**, with no resolved minimum or recovery. The longest run is a coarse step diagnostic only. Values below −1 imply negative fourth moments in this closure and cannot be physical probability moments. [Full output](dips.txt) includes small-wave-number residuals. No continuum extrapolation of the minima is made.

To control the radial term write $u=f_x+A f=e^{-Ax}\partial_x(e^{Ax}f)$ at fixed lag. Then $u(0)=0$, $\partial_x u(0)=2B-A^2$, and for $C,f\ge0$ its weighted sign records slopes relative to the matched Gaussian. Where the initial slope dominates, a negative fourth-moment deviation gives a negative radial source at small x. The entire radial response in (1), denoted by $\alpha_R$, is exactly
$$
 \alpha_R(y)=\frac{2}{A(y)^2}\int_{v+w\le y,\ v,w\ge0}
 R(y-v-w)\,dA(v)\,dA(w).
$$
Consequently $|\alpha_R(y)|\le2\sup_{s\le y}\int dw(k)\, |C(k,s)u(x,s)|$. This follows by positivity of $dA$ and bounding the triangle by the square. It highlights why small radial residuals early on cannot bound the dip. In particular the long-lag d = 20 estimate requires a sizable weighted mismatch. The early-limit proof works also at fixed d with bounded cutoff and arbitrarily large density in MK, since $k^2/M_*$ then vanishes uniformly. Equation (3) decreases monotonically to −1 and has no recovery. It is insufficient as a dimension-specific mechanism for the minimum.

These are results **within** microscopic Brownian MCT. They identify an early negative contribution, without a theorem of strict monotonicity for every choice of density or a prediction that exact particle dynamics must have the dip. In particular (3) is a specified early-time limit, separate from the later negative quartic moments discussed in the source appendix.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
