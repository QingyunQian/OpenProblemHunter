# The breathing pair still crosses, but a higher radial mode is already growing

For the nodeless radial branch and the singly charged branch I find a breathing crossing in the full radial linearization. Its position changes appreciably in the vortex-free case. Removing steady current at fixed density strongly damps the pair. Conversely, maintaining a Gaussian stationary density with the appropriate current still allows growth. The stationary density correction actually suppresses growth relative to that control.

## Open radial basis

Use oscillator units, $`p=\gamma/(\hbar\omega)`$, $`a=g/\Gamma`$, $`l=|\ell|`$ and field unit $`\sqrt{\gamma/\Gamma}`$. The stationary field $`e^{i\ell\varphi-i\mu t}f(r)`$ solves

```math
[H_l-\mu+ip/2+W|f|^2]f=0,\qquad
 W=p(a-i/2),\qquad
 H_l=\tfrac12[-\partial_r^2-r^{-1}\partial_r+l^2/r^2+r^2] .
```

Allow independent complex coefficients in the first $`n`$ orthonormal radial modes (measure $`dx`$, $`x=r^2`$)

```math
\varphi_j=x^{l/2}e^{-x/2}P_j(x),\qquad
 P_j=\sqrt{j!/(j+l)!}\ L_j^l(x),\qquad E_j=2j+l+1 .
```

This extends the shape as well as the phase and imposes regularity at the origin and decay at infinity. Quartic matrix elements are Gaussian quadratures with weight $`x^{2l}e^{-2x}`$, exact for the polynomial factors with the rule used here. Fix the first coefficient real positive, solve the complex projected equations and real $`\mu`$ together, initialized on $`\sqrt{2(1+l)}\varphi_0`$ with $`\mu=1+l+pa`$. The amplitude is selected at weak pumping by gain balance $`\int|f|^4=\int |f|^2`$.

In the rotating frame linearize without any restriction on radial perturbations

```math
i\partial_t h=(H_l-\mu+ip/2+2W|f|^2)h+W f^2\bar h .
```

Diagonalize the real doubled generator, with time convention $`e^{\lambda t}`$. Follow the pair from frequency 2 at small $`p`$. The positive-frequency member is identified by proximity to $`2i`$, well separated from the next pair near $`4i`$. At the reported crossings its squared coefficient fraction in the two real quadratures of $`j=1`$ is at least .887 with 48 functions. This is the oscillator width perturbation since $`P_1`$ is proportional to $`l+1-x`$. The two winding signs are identical for this radial test.

## Comparison to the original projection

For reproducibility the projected column uses Eqs. (14), (25), (A.6) and (A.13) of [Krauß et al.](https://arxiv.org/abs/2608.28862). Writing $`w`$ for the dimensionless squared width in their stationary formulas, set

```math
d_l=\begin{cases}1/3-\log(4/3),&l=0,\\11/27-\log(4/3),&l=1,\end{cases}
 \quad A=1+\frac{d_l p^2}{4(1+l)},\quad B=\frac{pa}{1+l}.
```

Use the positive root $`Aw^2-Bw-1=0`$ and solve $`4-p^2/[2(1+l)]-2B/w-4/w^2=0`$. For the full calculation find the root of $`\operatorname{Re}\lambda_1=0`$ by bracketing in $`0\le a\le.6`$. In both columns the threshold shown is **$`\Gamma/g=1/a`$**. Increasing through it makes the breathing mode grow. The frequency and other growth rate columns are in trap frequency units.

| $`l`$ | $`p`$ | projected | full radial | breathing frequency | growth near $`4i`$ |
|---:|---:|---:|---:|---:|---:|
|0|.10|36.606|45.502|1.99875|.01248|
|0|.20|18.231|22.744|1.99501|.02483|
|0|.30|12.073|15.154|1.98879|.03693|
|0|.50|7.087|9.074|1.96908|.05987|
|0|.75|4.514|6.020|1.93132|.08485|
|0|1|3.150|4.474|1.88002|.10375|
|1|.10|32.250|32.236|1.99937|.01248|
|1|.20|16.091|16.088|1.99749|.02482|
|1|.30|10.689|10.692|1.99435|.03689|
|1|.50|6.341|6.351|1.98415|.05964|
|1|.75|4.130|4.149|1.96368|.08388|
|1|1|2.993|3.020|1.93367|.10087|

The threshold ratios agree within $`2\times10^{-6}`$ between 32 and 48 modes. The code also embeds each stationary vector and breathing eigenvector in twice the basis, applying the larger operators to the padded vectors. At 48 modes the largest respective residual norms are below $`6\times10^{-6}`$ and $`2.2\times10^{-5}`$. These convergence checks give numerical evidence. They are not rigorous spectral inclusions for a non-normal generator. The real part decreases on the checked grid of 13 equally spaced values of $`a`$ at each $`p`$, with opposite signs also checked at $`0.95`$ and $`1.05`$ times the fitted root.

## Current controls

To separate stationary deformation from the effect of current, put $`f=R e^{iS}`$, $`v=S'`$ and use real quadratures $`h=e^{iS}(\alpha+i\beta)`$. The stationary continuity equation implies

```math
(rR^2v)'=p rR^2(1-R^2).
```

In this frame the linearized generator is

```math
\begin{pmatrix}T-pR^2&H_R\\-H_R-2paR^2&T\end{pmatrix},
 \qquad
 T=-v(\partial_r-R'/R),\qquad
 H_R=H_l-\mu+paR^2+v^2/2 .
```

Here $`H_R R=0`$. In the radial measure $`T+T^\dagger=p(1-R^2)`$. The transport term can therefore add gain to fluctuations probing the dilute part of the profile. Two counterfactuals isolate different pieces of this equation.

1. Keep the computed $`R`$, but impose zero stationary flow. This is achieved by adding $`v^2/2`$ to the trap and using the spatial gain $`p R^2`$ in place of $`p`$ while retaining nonlinear loss. The displayed matrix then has $`T=0`$ and the same $`H_R`$. Thus dynamic advection and the gain imbalance sustaining the flow have been removed together.
2. Keep uniform pumping, but enforce the stationary Gaussian family $`R^2=2(1+l)y^l e^{-y}`$, $`y=r^2/w`$, with $`w`$ from the projection. The continuity equation gives $`v`$ by integration from zero. Choose the extra real trapping potential pointwise so this $`R`$ satisfies $`H_R R=0`$. This gives the scaled oscillator shifted to ground energy zero for $`H_R`$, with eigenvalues $`2j/w`$. Allow **all** radial perturbations. In the scaled basis the transport matrix is

```math
T_{ij}=-p\int_0^\infty P_i(y)P'_j(y)
 \left[e^{-2y}\sum_{k=0}^{2l}\frac{(2y)^k}{k!}
             -e^{-y}\sum_{k=0}^{l}\frac{y^k}{k!}\right]dy .
```

The bracket is the integrated source divided by the amplitude prefactor, using $`l=0,1`$. The checker verifies the symmetric-part identity above.

At the full radial threshold the growth rates in these controls are

| $`l`$ | $`p`$ | no steady flow at full density | Gaussian stationary density with flow |
|---:|---:|---:|---:|
|0|.2|−.05002|+.000291|
|0|.5|−.12524|+.004637|
|0|1|−.25143|+.039201|
|1|.2|−.05003|+.000236|
|1|.5|−.12549|+.003765|
|1|1|−.25364|+.032283|

The actual system has zero breathing growth at those points by construction. The driven current terms matter strongly. Static non-Gaussian deformation is unnecessary for positive growth in the second control and reduces it in this comparison. The controls change external fields to preserve stationary consistency. They do not assign the effect uniquely to velocity independently of the required spatial gain balance. Both controls allow time-dependent deformations.

## The crossing is not the first instability

The neighboring pair in the table is already growing. As a further check, at small $`p`$ and bounded $`a`$, nondegenerate first-order perturbation of the $`4i`$ mode gives

```math
\operatorname{Re}\lambda_2
 =p\left[\tfrac12-\int \varphi_2^2\,2(1+l)\varphi_0^2\,dx\right]+O(p^2)
 =p/8+O(p^2)
```

for both $`l`$. The integral is $`3/8`$ by the degree-two Laguerre polynomial. The anomalous block couples to the opposite branch and has no diagonal contribution at first order. Uniform gain is active even in low-density wings. Thus the breathing boundary alone cannot separate a fully stable stationary cloud from an unstable one for this unbounded uniform-pump equation.

[Output](output.txt) after each pump and projected threshold lists truncation, full threshold, frequency, width overlap, next-mode growth, Gaussian and flow-removed controls, two enlarged-basis residuals, and the lowest eigenvalue of $`H_R`$ in the flow-removed calculation.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
