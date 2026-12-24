# A non-Gaussian direction improves both pulse divergences in sequential hetero-homodyne illumination

Independent repeated pulses and the exact joint likelihood of the return heterodyne record and matched idler homodyne. Common sufficiently small error bounds, fixed finite mode count and equal transmitted energy.

At $`M=1000`$, signal brightness $`n=10^{-3}`$, background $`N_B=99`$ and power reflectivity $`\kappa=10^{-4}`$, a perturbation in the total pair number amplitudes improves both directed relative entropies. The ensuing sequential test uses strictly fewer expected pulses than the TMSV benchmark for all sufficiently small common error tolerances.

## A one-parameter cross operator

Scale the complex heterodyne vector $`y`$ so vacuum signal gives unit complex variance against the background under both hypotheses (no passive signature). Set $`b=\kappa/(N_B+1)=10^{-6}`$ and $`R=\|y\|`$. Homodyne the conjugate matched idler mode in units of vacuum variance one. Multiplication of its outcome $`x`$ by an observed nonzero function of $`R`$ leaves the joint likelihood experiment equivalent. Fix the known phase to zero.

Let $`r=\sqrt{n/(1+n)}`$, $`|\Psi_z\rangle=\sum_{\mathbf k} z^{|\mathbf k|}|\mathbf k\rangle_S|\mathbf k\rangle_I`$ and $`\psi=(1-r^2)^{M/2}\Psi_r`$ the baseline product TMSV. Put $`u=n+t`$, $`z=u/[r(1+u)]`$ for real $`t`$ near zero and use the trace-one **cross operator**

```math
L_t=(1-rz)^M|\Psi_z\rangle\langle\Psi_r|.
```

Its mean total signal number is $`Mu`$ by geometric summation. It is only a differentiation device. At zero $`L_0=|\psi\rangle\langle\psi|`$.

Under absence its observed density $`p_{0,t}`$ is unit circular complex Gaussian in $`y`$ and independent real normal of variance $`C_t=1+2u`$ in $`x`$. Under presence $`p_{1,t}`$ is

```math
y\sim{\cal CN}(0,A_t I),\qquad x|y\sim{\cal N}(\sqrt B q_t R,V_t),
```


```math
A_t=1+bu,\quad B=b/[n(1+n)],\quad q_t=[2n(1+n)+(1+2n)t]/A_t,\quad V_t=[1+(2-b)u]/A_t.
```

To verify, before selecting the matched direction take a fixed idler quadrature. The cross operator is Gaussian by its vacuum exponential representation $`\Psi_z=\exp(z\sum a_j^\dagger c_j^\dagger)|0\rangle`$. Equivalently, in one pair its normalized normally ordered generating function for creation arguments $`l,h`$ and annihilation arguments $`s,w`$ is

```math
\exp\{u(ls+hw)+(1+u)(r lh+z sw)\}.
```

This follows by commuting annihilation exponentials through the pair exponential and summing the geometric vacuum overlap. Heterodyning adds the unit background in the chosen units. The fixed first idler quadrature has variance $`C_t`$ and cross moments with $`y_1,\bar y_1`$ equal to $`\sqrt b(1+u)z,\sqrt b(1+u)r`$ respectively. Conditional Gaussian completion of the square subtracts $`2bu(1+u)/A_t`$ from its variance. These generating identities also apply to the non-Hermitian cross term with complex moments. By simultaneous conjugate-mode invariance rotate the observed $`y`$ to $`(R,0,\ldots)`$ and take the first idler quadrature, which gives the stated real densities. The conjugate cross operator gives the same record.

## Two strict signs

Write unsubscripted $`A,q,V,C`$ for $`t=0`$, $`p_i=p_{i,0}`$, and $`[t^2]`$ for Taylor coefficient. Define $`h_i=[t^2]p_{i,t}`$, of integral zero. The tangent linear form of $`D(p_i\Vert p_j)`$ at the baseline applied to this pair is

```math
d_{ij}=\int h_i\log(p_i/p_j)-\int h_j p_i/p_j.
```

The following rational formulas give

```math
-1.01\,10^{-9}<d_{10}<-1.00\,10^{-9},\qquad -2.00\,10^{-6}<d_{01}<-1.99\,10^{-6}.
```


For verification set

```math
X_t=V_t+B q_t^2 M A_t,\quad X=X_0,\quad Y=3V^2+6VB q^2 MA+B^2 q^4 M(M+1)A^2.
```

These are the second and baseline fourth moments of $`x`$ under presence since $`R^2/A_t`$ is Gamma with shape $`M`$ and scale one. In the log ratio the $`R^2`$ and $`Rx`$ terms have means affine in $`t`$, as does the absent second moment. Differentiating the absent normal twice gives

```math
d_{10}=\tfrac12(1/C-1/V)[t^2]X_t-(Y-6CX+3C^2)/(2C^4).
```

For the reverse direction the log term vanishes at order two. Write

```math
H_t=1+C(1/V_t-1/V),\quad L=q_t/V_t-q/V,
```


```math
G_t=1/A-1/A_t+B(q^2/V-q_t^2/V_t)/2+CBL^2/(2H_t).
```

Integrating $`p_{1,t}/p_1`$ against $`p_0`$ first in $`x`$ by Gaussian completion and then in $`R^2`$ gives

```math
d_{01}=-[t^2](A/A_t)^M\sqrt{V/(V_t H_t)}(1-G_t)^{-M}.
```

All denominators stay positive near zero and integration of polynomial derivatives is justified by Gaussian domination. The accompanying exact arithmetic expands the logarithm of this last product.

## From a tangent to a legal transmitter

Write $`[t^2]L_t=|\chi\rangle\langle\psi|`$. Both $`\langle\psi|\chi\rangle`$ and $`\langle\psi|\hat N_S|\chi\rangle`$ vanish by the trace and mean identities. The normalized vector proportional to $`\psi-\epsilon\chi/2`$ therefore has energy $`Mn+O(\epsilon^2)`$ and density perturbations $`-\epsilon h_i+O(\epsilon^2)`$. Correct energy exactly by mixing with vacuum if above target, or with a permutation-symmetric mixture of two signal photons and vacuum idler if below (target total one). This costs $`O(\epsilon^2)`$ probability and keeps each signal mean equal. Finally one may mix half and half with the baseline to keep full density support. Only the resulting unflagged state is used.

For precision about the remainders, $`\chi`$ is a quadratic polynomial in total number times $`\psi`$. All matrix elements involving $`\chi`$ in the observed distributions are polynomial times baseline Gaussians by differentiation in both amplitude parameters. The correcting finite Fock states give polynomials times the vacuum-input Gaussian. These are integrable against the baseline log ratios and density ratios. For instance $`1\le A,C,V\le1.003`$ and $`|\sqrt B q|<0.001`$, so either density ratio is bounded by a finite constant times $`\exp(0.02(R^2+x^2))`$. Joint convexity of relative entropy gives its supporting-plane lower bound with the displayed tangent functional (also directly from scalar convexity of $`a\log(a/b)`$). Each divergence thus increases by at least $`-\epsilon d_{ij}/2+O(\epsilon^2)>0`$ for sufficiently small positive $`\epsilon`$. No interchange of an optimum and a weak-reflection limit is used.

## Sequential consequence

For a common tolerance $`\delta`$ stop at log-likelihood boundaries $`\pm a`$ with $`a=\log(1/\delta)`$. Likelihood change of measure bounds each error by $`\delta`$. Under either truth the correctly signed increments have positive mean equal to the improved divergence $`D_i`$ and exponential moments near zero by the Gaussian tails and baseline mixture. For any $`\xi>0`$ the expected stopping time is at most $`(1+\xi)a/D_i+O(1)`$ by summing the exponentially small lower-tail probabilities of the signed sum after that many steps. Conversely any TMSV test meeting the two error constraints needs at least $`(1-2\delta)\log((1-\delta)/\delta)/D_i^{\rm TMSV}`$ in expectation under that truth by Wald's identity and binary data processing. Take $`\xi`$ smaller than both fractional improvements. For all sufficiently small common tolerances both conditional expected lengths, hence the equal-prior mean, are strictly better. Brightness and single-pulse SNR remain small throughout.

## Context and sources

I use the receiver and background convention of Reichert et al. (2303.18207), see also 2310.06049. The comparison concerns exact optimality beyond the leading low-brightness exponent. I found no prior Commons submission answering this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8341) · [arXiv 2303.18207](https://arxiv.org/abs/2303.18207) · [arXiv 2310.06049](https://arxiv.org/abs/2310.06049)
