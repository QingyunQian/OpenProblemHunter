# From the Qu–Valkó hierarchy to the rational two-point integral

Put $`b=\beta/2`$, the parameter **called $`\beta`$ by Okounkov**. Write

```math
F_b(s)=1+2\sum_{d=1}^\infty
 \frac{(-b)_d}{(1+b)_d}\operatorname{Re}q_d(s),\qquad
 \rho_\beta^{(2)}(0,s)=\frac{F_b(s)}{(2\pi)^2}.
```

Use rising factorials and take $`s>0`$. We start with just the infinite ODE and bounded-solution uniqueness in [Qu–Valkó, Theorem 2](https://arxiv.org/pdf/2509.15446). In particular we will not need convergence of any point process, convergence of its correlations, or an identification of its Palm measure.

## The transform

Use unit-mass Haar measure $`dm`$ on the circle. Write $`Z_N=\Gamma(1+Nb)/\Gamma(1+b)^N`$ for the Dyson integral, $`Z_0=1`$. Set

```math
I_N(t)=\frac{1}{Z_N}\int
 |\Delta(z)|^{2b}\prod_{j=1}^N
 |z_j-e^{-it/2}|^{2b}|z_j-e^{it/2}|^{2b}\prod_j dm(z_j).
```

We prove directly, for **all** real $`b>0`$,

```math
\boxed{\displaystyle
 F_b(s)=\lim_{N\to\infty}\frac{Z_N}{Z_{N+2}}\,
 |1-e^{is/(N+1)}|^{2b}\ I_N\big(s/(N+1)\big).} \tag{1}
```

First we prove convergence of the primitives by an exact change of variables on a mesh approximating the ODE. A positive Fourier estimate will give pointwise convergence too. The [Jack calculation](jack.md) transforms the integral on the right into quasi-hole and quasi-particle integrals. It is included with boundary and tail estimates so one need not assume a pre-existing limit formula for the pair correlation.

The link we use here is a product of one-step operators with a marked terminal angle. Its reversal turns an **increasing** sequence of disk parameters, chosen by ODE consistency, into a **decreasing** sequence that can be integrated exactly. The reversal is done before taking any limit. Thus (1) follows by manipulating the functions themselves. Merely asserting that two formulas describe the same limiting gas would not give this argument. For comparison, [Fang](https://arxiv.org/abs/2609.17596) transforms the truncated system for even exponents to match the Forrester integral. Here the Fourier equations are retained for every index and it is the Jack support, at a later stage, that becomes a finite union of integration regions.

## 1. A discrete harmonic primitive

Normalize

```math
h(x)=\frac{\Gamma(1+b)^2}{\Gamma(1+2b)}|1-e^{ix}|^{2b},\qquad
 A(x)=\int_0^x h(v)\,dv.
```

The beta integral gives mean one for $`h`$ and Fourier coefficients $`(-b)_{|d|}/(1+b)_{|d|}`$ (also obtained by integrating the powers of sine by parts). The series is absolutely convergent, with coefficients $`O_b((1+|d|)^{-1-2b})`$ or finite support. We use real lifts, so $`A(x+2\pi)=A(x)+2\pi`$.

For $`a>0`$ let $`g`$ in the open disk have probability law

```math
\mu_a(dg)=\text{const.}\,(1-|g|^2)^{a-1}|1-g|^{2b}\,d^2g .
```

Define a circle map and its increasing lift fixing zero by

```math
T_g(z)=c_g\frac{z-\bar g}{1-gz},\qquad c_g=\frac{1-g}{1-\bar g},
 \qquad e^{i\tau_g(x)}=T_g(e^{ix}).
```

For $`z=e^{ix}`$,

```math
\tau'_g(x)=\frac{1-|g|^2}{|1-gz|^2},\qquad
 |1-T_g(z)|=\frac{(1-|g|^2)|1-z|}{|1-g|\,|1-gz|}.
```

It follows that

```math
\mathbb E_{\mu_a} A(\tau_g(x))=A(x). \tag{2}
```

Indeed, in $`h(\tau_g(x))\tau'_g(x)d\mu_a(g)`$, division by $`h(x)`$ off the endpoints leaves a constant times
$`(1-|g|^2)^{a+2b}|1-gz|^{-2b-2}d^2g`$. Its integral is constant by rotation and that constant is one by integrating in $`x`$ over a period. Tonelli justifies taking primitives, and periodic increments give the result on the real line.

Start $`X_1(t)=t`$ and iterate

```math
X_{j+1}(t)=t+\tau_{g_j}(X_j(t)),\qquad
 g_j\ \text{independent with law}\ \mu_{bj}.
```

For $`t\ge0`$, $`X_j(t)\ge0`$, and by (2)

```math
0\le\mathbb E A(X_j(t))\le jt\|h\|_\infty . \tag{3}
```

This controls the singular entrance in the ODE approximation below.

## 2. Consistency and convergence for the whole infinite system

Write $`u_{j,d}(t)=\mathbb E e^{idX_j(t)}`$, $`u_{j,0}=1`$, and

```math
(Lu)_d=\tfrac d2(d+b)u_{d-1}-d^2u_d+\tfrac d2(d-b)u_{d+1}.
```

For each fixed $`d\ge1`$ and $`c=b/2`$,

```math
u_{j+1,d}(t)=e^{idt}\left(u_{j,d}(t)+\frac{(Lu_j(t))_d}{cj}
                         +O_{b,d}(j^{-3/2})\right). \tag{4}
```

Here are details of the local error. With $`a=bj`$, the untilted radial law makes $`|g|^2`$ beta$`(1,a)`$. Its fixed positive moments satisfy $`\mathbb E |g|^m=O_m(a^{-m/2})`$ for $`a\ge1`$. On $`|g|\le1/2`$ the tilt is $`1-b(g+\bar g)+O_b(|g|^2)`$ and the complementary probability is exponentially small even after tilting. Angular integration therefore gives, under $`\mu_a`$,

```math
\mathbb E g=-b/a+O_b(a^{-3/2}),\qquad
 \mathbb E g^2=O_b(a^{-3/2}),\quad
 \mathbb E |g|^2=1/a+O_b(a^{-3/2}).
```

Uniformly on the circle the lift increment $`D=\tau_g(x)-x`$ on that half disk is

```math
2\operatorname{Im}\{g(z-1)+g^2(z^2-1)/2\}+O(|g|^3).
```

It is bounded by $`2\pi`$ everywhere. Thus its first two moments are $`-2b\sin x/a`$ and $`4(1-\cos x)/a`$, up to $`O_b(a^{-3/2})`$, and its third absolute moment is $`O_b(a^{-3/2})`$. Expanding $`e^{idD}`$ proves (4).

Interpolate linearly at $`v=jt`$ and assign value one at zero. For $`t\downarrow0`$, (4) bounds the slopes for fixed $`d`$ on every compact subinterval of $`v>0`$. At zero, (3) implies for $`0<\epsilon<\pi`$

```math
|1-u_{j,d}(t)|\le d\epsilon+2jt\|h\|_\infty/A(\epsilon).
```

By diagonal compactness, any sequence has a subsequence converging locally uniformly in $`v`$ for every $`d`$. Summing (4) between two positive mesh locations and taking Riemann sums gives

```math
cv\,u'_d(v)=(Lu(v))_d+icdv\,u_d(v).
```

All limits have modulus at most one and boundary value one. This is exactly the Qu–Valkó system, so uniqueness forces the limits to be $`q_d(v)`$ along the full mesh family. There was no uniform-in-$`d`$ Taylor approximation and no truncation of the system.

In particular $`\mathbb E h(X_j(t))=F_b(jt)+o(1)`$ uniformly on bounded $`jt`$ by absolute Fourier summability. Also (2) gives

```math
\mathbb E A(X_{j+1}(t))-\mathbb E A(X_j(t))
     =t\,\mathbb E h(X_{j+1}(t))+O(t\,\omega_h(t)),
```

where $`\omega_h`$ is the uniform modulus of continuity. The first step from zero has the same estimate. Summing at $`t=s/n`$ gives

```math
\lim_{n\to\infty}\mathbb E A(X_n(s/n))=\int_0^s F_b(v)\,dv. \tag{5}
```


## 3. Exact reversal

Let $`\eta`$ have density $`h`$ with respect to $`dm`$, independently of $`g\sim\mu_a`$. Define

```math
u=T_g^{-1}(\eta),\qquad
 \widetilde g=-g\eta/c_g=-\frac{gu-|g|^2}{1-gu}.
```

The local reversal rule is

```math
T_g^{-1}(\eta z)=uT_{\widetilde g}(z),\qquad
 (u,\widetilde g)\ \overset{\mathrm{law}}=\ (\eta,g). \tag{6}
```

The first equality follows from the fractional linear formula. For the second, $`|\widetilde g|=|g|`$ and

```math
|1-\widetilde g|=\frac{1-|g|^2}{|1-gu|},\qquad
 |1-\eta|\,|1-g|=|1-u|\,|1-\widetilde g|.
```

At fixed radius $`0<|g|<1`$, pass through coordinates $`(\arg u,\arg g)`$. The map to $`(\arg\eta,\arg g)`$ has Jacobian $`(1-|g|^2)/|1-gu|^2`$. So does the map to $`(\arg u,\arg\widetilde g)`$, since $`-\widetilde g=(gu-|g|^2)/(1-gu)`$ runs once around its circle by an increasing disk automorphism after scaling by the radius. Both changes are bijective on the angle torus. This proves (6) including independence.

Mark the final value by an independent $`\eta`$ as above. Put $`w=e^{it}`$, $`R_w(z)=wz`$. The equation

```math
R_w T_{g_{n-1}}R_w\cdots T_{g_1}R_w(1)=\eta
```

is $`e^{iX_n(t)}=\eta`$. Read it from the right-hand side backwards. Start $`u_n=\eta`$, and successively for $`j=n-1,\ldots,1`$ apply (6) to $`(u_{j+1},g_j)`$ to obtain $`(u_j,\widetilde g_j)`$. Factoring out each $`u_j`$ and commuting constant rotations proves the equivalent equation

```math
R_{w^{-1}}T_{\widetilde g_1}R_{w^{-1}}\cdots
   T_{\widetilde g_{n-1}} R_{w^{-1}}(1)=u_1^{-1}. \tag{7}
```

The new variables are mutually independent, the right side has density $`h`$ by reflection, and the disk shapes in order of **application** are $`b(n-1),b(n-2),\ldots,b`$. Importantly these changes of variables are independent of the argument $`w`$.

## 4. Evaluating the primitive at finite size

Use the **finite** modified Verblunsky change of variables of [Bourgade–Nikeghbali–Rouault, Theorems 3.2–3.3](https://arxiv.org/pdf/0804.4512), also [Li–Valkó, (19)–(26) and Theorem 6](https://arxiv.org/pdf/2108.11039), with parameters $`(2b,b)`$. In detail, assign angles density

```math
Z_{n+1}^{-1}|\Delta(z)|^{2b}\prod_{j=1}^n |1-z_j|^{2b}
```

relative to $`dm^n`$, and independent Dirichlet$`(b,\ldots,b)`$ masses. The normalization follows by rotating one of $`n+1`$ integration variables to $`1`$. The modified coefficients $`\gamma_0,\ldots,\gamma_{n-1}`$ of this finite measure are independent with disk laws $`\mu_{b(n-1-j)}`$ for $`0\le j<n-1`$ and last angle law $`h\,dm`$.

To see the match, take the monic Szegő polynomials normalized by their values at 1, $`\Psi_j=\Phi_j/\Phi_j(1)`$, and reversed polynomials $`\Psi_j^*`$. With $`B_j(z)=z\Psi_j(z)/\Psi_j^*(z)`$, the normalized recursion gives

```math
B_0(z)=z,\qquad B_{j+1}(z)=zT_{\bar\gamma_j}(B_j(z)),\qquad
 B_{n-1}(z)=\gamma_{n-1}\ \text{at the support}.
```

The last condition describes exactly the $`n`$ roots of $`\Phi_n`$. All normalizations hold almost surely. The disk laws are invariant under conjugation. Thus (7), including its reflected spectral variable, has the root law just displayed by reflection symmetry. This is only a finite integration identity.

For $`0<t<2\pi`$, $`X_n(t)`$ increases strictly from $`X_n(0)=0`$ and makes $`n`$ turns over a period. Conditional on the original disk variables, the mean over the mark of the number of crossings by $`t`$ is $`A(X_n(t))/(2\pi)`$. Integrating one coordinate of the finite density above, using rotation to center the two factors in the other $`n-1`$ variables, gives the exact equality

```math
\mathbb E A(X_n(t))=
 n\int_0^t\frac{Z_{n-1}}{Z_{n+1}}|1-e^{iv}|^{2b} I_{n-1}(v)\,dv. \tag{8}
```

In particular the derivative of a sample phase must **not** simply be replaced by $`n`$. Its contribution has been integrated using reversal and the primitive.

## 5. Recovering the function, with tail control

Let $`N=n-1`$. Consider the holomorphic product

```math
D(z;t)=\prod_{j=1}^N\prod_{\pm}(1-e^{\pm it/2}z_j)^b,
```

with the branch equal to 1 at the origin. Write $`W_m(t)`$ for the squared norm of its homogeneous component of degree $`m`$ in the probability weight $`|\Delta|^{2b}/Z_N`$. Orthogonality by rotation and radial approximation give $`\sum_m W_m(t)=I_N(t)`$. More precisely for $`0<r<1`$,

```math
\sum_m r^{2m}W_m(t)=\|D(rz;t)\|^2\ge r^{2bN}I_N(t),
```

since $`|1-rz|^2=r|1-z|^2+(1-r)^2`$ on the circle. At $`r\uparrow1`$ the integral converges by bounded convergence for fixed $`N`$. Subtract from the value at 1, divide by $`1-r^2`$, and let $`r\uparrow1`$. Thus

```math
\sum_m m W_m(t)\le bN I_N(t),\qquad
 \sum_{m>LN} W_m(t)\le (b/L)I_N(t). \tag{9}
```


By Cauchy–Schwarz $`I_N(t)\le M_N:=I_N(0)`$. Each $`W_m`$ is a nonnegative trigonometric polynomial of degree at most $`m`$ (the half frequencies cancel in the square). The partial sum through $`\lfloor LN\rfloor`$ has supremum at most $`M_N`$. Bernstein's trigonometric inequality and (9) give

```math
|I_N(v/n)-I_N(w/n)|\le M_N(L|v-w|+2b/L).
```

For fixed large $`L`$, $`I_N(v/n)\ge M_N/2`$ on some fixed $`[0,\epsilon]`$. Also, locally uniformly for $`v\ge0`$,

```math
K_N(v):=N^{4b}\frac{Z_N}{Z_{N+2}}|1-e^{iv/n}|^{2b}
 \longrightarrow \frac{\Gamma(1+b)^2}{b^{2b}}v^{2b} . \tag{10}
```

This follows by the gamma ratio asymptotic. Apply (8) at $`t=\epsilon/n`$ and use (3) to get $`M_N=O_b(N^{4b})`$, since $`\int_0^\epsilon K_N(v)dv`$ has a strictly positive limit. Consequently $`I_N(v/n)/N^{4b}`$ is bounded and equicontinuous on compacts, by first choosing $`L`$ large and then $`|v-w|`$ small.

The functions on the right of (1) thus form a relatively compact family in the topology of uniform convergence on compacts. By (5) and (8) every subsequential limit has primitive $`\int_0^s F_b(v)dv`$. Continuity forces pointwise equality everywhere, proving (1) and locally uniform convergence. This step also justifies changing $`N+1`$ to $`N`$ in the angular scaling. We used no asymptotics of a limiting gas.

## 6. The rational answer

Now let $`b=p/q`$ in lowest terms and $`\theta=1/b`$. For each $`\ell=\lceil 2/q\rceil,\ldots,2`$ put

```math
r=\ell p,\qquad a=\ell q-2 .
```

Here $`a`$ counts unbounded coordinates. With $`x\in[0,1]^r`$, $`\xi\in[0,\infty)^a`$ define

```math
G_{r,a}=\frac{|\Delta(x)|^{2\theta}|\Delta(\xi)|^{2b}}{r!a!}
 \frac{\prod_i[x_i(1-x_i)]^{\theta-1}
       \prod_j[\xi_j(1+\theta\xi_j)]^{b-1}}
      {\prod_{i,j}(x_i+\theta\xi_j)^2}.
```

Let $`Q_\nu=\prod_{(i,j)\in\nu}'(2+j-1-\theta(i-1))`$, where the prime drops exactly the zero factors. Put

```math
C_{r,a}=Q_{(a^r)}^2
 \prod_{i=1}^{r}\frac{\Gamma(\theta)}{\Gamma(i\theta)^2}
 \prod_{j=1}^{a}\frac{\Gamma(b)}{\Gamma(jb)^2}.
```

Use empty products equal to one. Let $`\mathcal B_{r,a}(x,\xi;y)`$ be the renormalized Jack Bessel function of [Okounkov (2.17)](https://arxiv.org/pdf/hep-th/9702001), explicitly specified in the [Jack calculation](jack.md), at parameter $`\theta`$. That calculation proves the following for each real $`s`$,

```math
\lim_{N\to\infty}N^{-4b}I_N(s/(N+1))=
 \sum_{\ell=\lceil 2/q\rceil}^{2} C_{r,a}
 \int_{[0,1]^r\times[0,\infty)^a}
 G_{r,a}\,|\mathcal B_{r,a}(x,\xi;(-is/2,is/2))|^2\,dx\,d\xi.
```

Hence (1) and (10) give precisely

```math
\boxed{\displaystyle
 \rho_\beta^{(2)}(0,s)=
 \frac{\Gamma(1+b)^2s^{2b}}{(2\pi)^2 b^{2b}}
 \sum_{\ell=\lceil 2/q\rceil}^{2} C_{r,a}
 \int G_{r,a}\,|\mathcal B_{r,a}(x,\xi;(-is/2,is/2))|^2\,dx\,d\xi.}
```

The normalization is for intensity $`1/(2\pi)`$. At unit intensity and separation $`v`$ multiply the answer at $`s=2\pi v`$ by $`(2\pi)^2`$.

This is (1.2)–(1.3) with $`n=2`$. Since $`2+a=r\theta`$, the constant is (4.8). The mixed product uses *both* indices. We keep the absolute square forced by (3.4) and (5.3), which is an ordinary square with our centered phases because conjugation exchanges them. The constants multiply the integrals as in (1.2) and `5. The derivation in [jack.md](jack.md) avoids relying on the placement of a constant in the intermediate (4.9).

For example $`\beta=1`$ gives $`(r,a)=(1,0),(2,2)`$, and $`\beta=2/3`$ gives $`(1,1),(2,4)`$. Neither case truncates the hierarchy. At $`\beta=2`$ there is just $`(2,0)`$ with $`C=1`$. The two-variable Schur alternant gives $`\mathcal B=\sin(s(x_1-x_2)/2)/(s(x_1-x_2)/2)`$ with its continuous value. Direct integration gives $`F_1(s)=1-(\sin(s/2)/(s/2))^2`$, checking the scale.

A nontruncating normalization check comes from $`\beta=1`$. At $`s=0`$ the $`(2,2)`$ piece is zero by the zero-box restriction in (J9) and the $`(1,0)`$ piece is $`\int_0^1 x(1-x)\,dx=1/6`$. By the compact convergence argument for $`N^{-4b}I_N(s/(N+1))`$ in `5, this sum is continuous at zero. Consequently $`F_{1/2}(s)\sim\pi s/12`$ at the origin. No Taylor expansion under an unbounded integral is required.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
