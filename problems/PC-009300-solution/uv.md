# A pointwise UV band with the specified gain

Here I finish specifying (2) in [the solution](proof.md) for the case in which the high-frequency gain is to hold **without** phase averaging. The point is to keep the short-pulse limit for all fixed momenta, including the entire growing band, while also allowing an octave of much shorter wavelengths to resolve substructure inside the same feature. The construction requires no change of initial state.

Set $`V_*=\delta^{-5/4}`$, $`w=\delta^{7/4}`$, $`\tau_*=-1+\delta/2`$ and $`\rho_c(s)=\rho(s+1/2)`$. For $`t\ge0`$ let $`\chi(t)`$ be the trapezoid which is zero up to $`1/2`$, rises linearly to 1 at 1, stays 1 to 2, and decreases linearly to zero at 3, staying zero beyond. Set $`u=|z|/V_*`$ and define the following function on $`[-L,L]`$, using zero off that support.


```math
d_\tau(z)=\chi(u)u^{-5}
 \rho_c\left(\frac{\tau-\tau_*-\pi/(4z)}{w}\right).
```


Use the **Bernstein polynomial** $`\mathcal B_n d_\tau(z)`$ after affine rescaling of $`[-L,L]`$ to $`[0,1]`$, $`n=\lceil\delta^{-10}\rceil`$. Explicitly, this is the mean of $`d_\tau(-L+2L Z/n)`$ with $`Z`$ binomial of size $`n`$ and probability $`(1+z/L)/2`$. My extra kernel is


```math
{\cal K}^{\rm hi}_\tau(z)=
 \frac{b}{\sqrt{2}\,w V_*^3}
 \left(\frac{z}{V_*}\right)^2
 {\cal B}_n d_\tau(z).
```


It has no constant term. The support in time is strictly inside the main feature for sufficiently small $`\delta`$, so this can equally be written as $`\gamma`$ times a smooth polynomial operator (divide only on the interior support). All time dependence is prescribed in clock gauge. There are no higher time derivatives.

## Separation and impulse estimates

At fixed arguments the binomial is a distance of order at least $`V_*`$ from the required support in its spatial variable. Its tail is bounded by $`2\exp[-c n V_*^2/L^2]`$ for an absolute $`c>0`$. The same bound up to polynomial factors holds for each fixed derivative by the finite-difference formula for Bernstein derivatives. This proves decoupling on the fixed legs including (7). Likewise the new term is negligible for $`|z|\ge4V_*`$.

Consider $`V_*\le x\le2V_*`$. The main spatial kick in this band is exponentially small from $`J`$. The Lipschitz constant of $`d_\tau`$ is $`O(1/V_*+1/(wV_*^2))`$, uniformly in time. The uniform polynomial error is at most this times $`L/\sqrt n`$, hence $`O(\delta^{15/4})`$. With the ideal kernel, $`x^4{\cal K}^{\rm hi}_\tau(\lambda x)`$ is exactly

```math
\frac{bx}{\sqrt2\,w}\rho_c((\tau-\tau_\lambda)/w),
 \qquad \tau_\lambda=\tau_*+\lambda\pi/(4x).
```

After dividing by $`x`$, the integrated replacement error is $`O_b((\delta/w)\delta^{15/4})=O_b(\delta^3)`$.

For clarity, evolve $`(h,Zh'/x)`$ with $`Z=1-\lambda x\gamma`$. The vacuum generator has a skew part of size $`x`$ and a bounded friction part. Thus its evolution and inverse are bounded on the pulse, regardless of $`x\delta`$. The kinetic perturbation in the generator has integral $`O_b(\delta x^2\delta^3)=O_b(\delta^{3/2})`$, since $`|\gamma|=O_b(\delta^3)`$. The spatial perturbation has bounded integral after the division by $`x`$. Duhamel and Gronwall therefore control all the replacements in this norm. During the individual subpulse $`xw=O(\sqrt\delta)`$, so freezing the first coordinate in the perturbation has $`O_b(\sqrt\delta)`$ relative-to-input-norm error and gives the jump $`\Delta h'=bxh/\sqrt2`$.

Initial data in this norm are $`O(x)`$ and the linear functional extracting the late constant outside the feature is $`O(1/x)`$ by the exit formula following (1). The resulting **absolute** error in $`D`$ is $`O_b(\sqrt\delta)`$, uniform in the octave. For $`\theta_\lambda=-x\tau_\lambda`$ the high-mode result is therefore

```math
D_\lambda=1+\frac b{\sqrt2}j(\theta_\lambda)
 (1-i\theta_\lambda)e^{i\theta_\lambda}+O_b(\sqrt\delta)
 =1+\frac{ib}{\sqrt2}\cos\theta_\lambda e^{i\theta_\lambda}
 +O_b(\sqrt\delta).
```


The phases differ by $`\pi/2`$. Thus the linear terms in the two powers cancel while their squared cosines sum to 1. The unpolarized gain is $`1+b^2/4+O_b(\sqrt\delta)`$ **pointwise** throughout the octave. The time scales $`1/w`$, the excited momenta, and the transient scale $`\sqrt{bx/w}`$ are all parametrically below $`L`$. This extra band is a deliberately engineered example. It establishes compatibility of the specified small-scale gain with the same infrared solution without requiring an exchange of noncommuting limits.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
