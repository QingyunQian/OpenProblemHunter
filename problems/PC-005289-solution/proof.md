# A first-collision sampler for all three persistent active DMFT kernels at finite density

## Model and result

I give a first-entry sampler for the complete nonstationary DMFT map at infinite persistence and a test at scaled packing fraction $`\widehat\varphi=3`$. The model used for the finite-density calculation has

```math
\widehat V(h)=\tfrac12(-h)_+^2,\qquad g_0(h)=\mathbf1_{h\ge0},
\qquad \widehat\zeta=\widehat v_0=1,\quad T_{\rm bath}=0.
```

Thus the initial gaps are those of an unoverlapped preparation. At time zero switch on the persistent drive and use a **finite** repulsive spring. The question permits short-range radial interactions. This choice avoids extrapolating any singular hard-wall response. I work with the DMFT equations as given, without claiming a microscopic derivation.

The key fact is a normalized probability law for a pair entering on a specified time step, up to a single scalar weight. It works even for singular Gaussian covariance, has no gap or tail cutoff, and gives an unbiased update of all three kernels for prescribed input kernels. A second result is a bound on the second moments of the weighted observables under time refinement. The numerical solution of the fixed point is statistical.

### Free paths encode both the displacement and the rare collision

Use Eqs. (23)–(29) of [Arnoulx de Pirey et al.](https://arxiv.org/pdf/2108.02407). Write $`K=\kappa, C=M_C, R=M_R`$, with $`C`$ here denoting **force** correlations. Let $`G(t,s)`$ be causal, $`G(s^+,s)=1`$, with

```math
\partial_t G(t,s)=-K(t)G(t,s)+\int_s^t R(t,r)G(r,s)\,dr .
```

For zero-mean Gaussian noise $`\xi`$ with covariance $`1+C(t,s)`$, define

```math
Z_t=\int_0^t G(t,s)\xi_s\,ds,\qquad
V_{ts}=\mathbb E Z_tZ_s,\qquad D_t=V_{tt}/2 .
```

The constant 1 in the covariance is **one** random persistent drive, common to all times. The equal-time one-particle displacement in Eq. (29) is exactly $`D_t`$. Indeed the single-particle response is $`G/2`$, and differentiating $`V_{ts}/2`$ in the first time gives the correlation equation with source $`\int_0^s(1+C(t,r))G(s,r)\,dr/2`$ and zero initial data. This half-variance identity must hold also in the discretization.

Set $`f(h)=(-h)_+`$, $`I_t=\mathbf1_{h_t<0}`$. The interacting gap and the retarded response to a perturbation inside the pair force satisfy

```math
h_t=h_0+D_t+Z_t+\int_0^t G(t,r)f(h_r)\,dr,
\qquad
H(t,s)=G(t,s)I_s-\int_s^t G(t,r)I_r H(r,s)\,dr .
```

The second equation follows by replacing $`f(h)`$ by $`f(h-P)`$ in the first, differentiating at zero and holding the bath fixed. Its right diagonal value is $`I_s`$. Tangencies or equalities at a given node have zero probability for the continuous gap law in this calculation. The updated kernels are $`\widehat\varphi/2`$ times the following three pair averages against $`e^{h_0}dh_0\,d\mathbb P(Z)`$ for $`h_0\ge0`$:

```math
I_t-f(h_t),\qquad f(h_t) f(h_s),\qquad I_t H(t,s)\quad(t\ge s).
```

This convention keeps the instantaneous term in $`K`$. The regular right-limit diagonal of $`R`$ is the weighted contact probability. In particular $`C`$ stays positive semidefinite when every sampled path is used for its whole outer product with a single nonnegative weight.

## First-entry identity

Use nodes $`0,\dots,m`$. Denote $`L_j=-D_j-Z_j`$. A trajectory that never has $`h_0<L_j`$ has no force, contact or response. Until first contact, its interacting path equals its free path, so the initial gaps giving first contact at step $`a`$ are exactly

```math
\max_{0\le i<a}L_i \le h_0<L_a.
```

Here $`L_0=0`$ enforces the initial preparation. The assertion also holds with implicit trapezoidal contact at step $`a`$ since solving $`h=x+\alpha(-h)_+`$ for $`\alpha\ge0`$ preserves the sign of $`x`$. The intervals partition the entire contributing gap range, regardless of recollisions.

Fix a stratum $`a\in\{1,\ldots,m\}`$. Substitute $`h_0=L_a-E`$; the measure factors into $`e^{L_a}\,d\mathbb P(Z)`$ and $`e^{-E}\,dE`$ truncated to the increment of the running maximum. Since $`D_a=V_{aa}/2`$, the first factor is normalized and gives the law of $`Z-V_{\cdot a}`$ with the $`Z`$ on the right freshly drawn under the original law. Completing the square in any independent-normal factor of $`Z`$ proves this even at rank one. Write

```math
q_i=Z_i-Z_a+\tfrac12(V_{ii}+V_{aa}-2V_{ia}),\qquad b=\min_{0\le i<a}q_i .
```

1. Draw $`Z`$ and compute $`b`$. Return zero if $`b\le0`$.
2. Put $`p=1-\exp(-b)`$. Draw $`U`$ uniform on $`(0,1)`$ and $`E=-\log(1-Up)`$. Use `expm1` and `log1p` for small arguments.
3. The whole **free** gap is $`q_i-E`$. Add the interaction by the causal equation above, starting at $`a`$. Evaluate all observables on this one trajectory.
4. Sum the sample means over $`a`$. Equivalently use equal allocations and a pooled mean with weight $`W=mp`$.

This proves the identity for any observable vanishing on contact-free paths. No measured collision frequency or estimated denominator enters the weight.

### Why the variance need not grow exponentially

Let the grid spacing be $`d=T/m`$ on a fixed horizon $`T`$. Suppose the standard deviation of one step of the free displacement is bounded by $`A d`$. This holds with bounded mean-square free velocity and can also be checked from $`V`$. Then

```math
W\le m(q_{a-1})_+\le AT|N|+A^2Td/2
```

in a coupling with a standard normal $`N`$, since $`q_{a-1}`$ is normal with mean half its variance. Moreover $`E\le-\log(1-U)`$. When $`G\ge0`$, as in the computation, $`f(h_i)\le E+(-q_i)_+`$. For every $`x>0`$, $`\Pr(-q_i>x)\le e^{-x}`$ because $`\mathbb E e^{-q_i}=1`$. Thus the force has bounded moments of all fixed orders independent of $`i,a,m`$. The contact response is bounded at fixed horizon by the Volterra series, for $`\sup G\le B`$ giving $`|H|\le B e^{BT}`$ (the corresponding discrete bound follows by the product $`(1+dB)^m`$ with the implicit diagonal moved to the left). For nonnegative $`R`$, also $`0\le H(t,s)\le G(t,s)I_s`$ in continuous time by comparison of the equations with damping $`K+I`$ and $`K`$. These estimates and Cauchy–Schwarz control second moments of each weighted entry uniformly under refinement. They are conditional on input kernels, with no uniform-in-density contraction assumption.

For comparison, in the free dilute bath $`Z_t=tN`$, $`D_t=t^2/2`$. At time $`t`$ an ordinary unshifted draw with **any** nonnegative initial gap needs $`N<-t/2`$ even to have negative free gap. First entry at late $`t`$ requires still more negative velocity. After tilting, $`b>0`$ requires simply $`N<d/2`$, since then all earlier $`(t_i-t_a)N+(t_i-t_a)^2/2`$ are positive. This eliminates the Gaussian rarity at its origin.

### Relation to previous work

[Huang's PC-3914 computation, section 2 of the proof](https://github.com/xiaohuang-6/pc-3914-active-glass-transition/blob/db7659df7e663fbb6a75b971c79c7e1aee3bcb08/proof.md) uses the same Gaussian exponential tilt with an all-time exponential partition and a gap below the **global** maximum for an ideal-gas preparation with finite persistence. The tilt itself is prior work. Here I partition by successive **first-hit intervals**, which gives a local flux weight with an explicit refinement bound and the nonoverlap constraint built in. I test the singular persistent-drive case and obtain an independent dilute benchmark for all three kernels. The one-dimensional hard-wall mapping of [Arnoulx de Pirey](https://arxiv.org/abs/2402.05091) treats a different boundary problem.

## Dilute benchmark from the collision flux

Use zero input kernels but retain the output factor $`\widehat\varphi/2`$. This is exactly the first dilute term in the expansion of the reference. Collision at time $`a`$ with inward speed $`u>0`$ corresponds to

```math
N=-a-u,\qquad h_0=a^2/2+au .
```

The Jacobian is $`u`$, hence the weighted flux is $`u\phi(u)\,du\,da`$ with $`\phi`$ the standard normal density. While in contact the force at age $`z=t-a`$ is

```math
F_z(u)=(1+u)(1-e^{-z})-z .
```

Indeed $`\partial_z f=u-z-f`$ from zero. Contact persists exactly for $`u>z/(1-e^{-z})-1`$ and there is no return after release, since free velocity is then positive and increasing. During a contact $`H(t,s)=e^{-(t-s)}`$ for $`a\le s<t`$. Consequently integrate the following row over $`0<z<t`$ and $`u`$ above that threshold, against $`(\widehat\varphi/2)\,u\phi(u)\,du\,dz`$, where $`\ell=t-s`$:

```math
\big(1-F_z,\ \mathbf1_{z\ge\ell}F_z F_{z-\ell},\
\mathbf1_{z\ge\ell}e^{-\ell}\big).
```

The code does the Gaussian integrals analytically by parts and only the age integral by quadrature. This is a continuum check, independent of the discrete solver. The finite spring is important. One should not compare its pointwise retarded kernel to the singular hard-wall result.

### Separate comparison with the published hard-sphere dilute limit

At the repulsive hard wall the contact force of a free-bath pair of age $`z`$ is $`u-z`$ up to release at $`z=u`$. Thus the contact mass without the density prefactor is $`\Phi(t)-1/2`$ where $`\Phi`$ is the standard normal CDF. The kernel at lag $`\ell`$ is

```math
(\widehat\varphi/2)\int_\ell^t [2\phi(z)+(\ell-2z)\Phi(-z)]\,dz.
```

This follows by integrating $`(u-z)(u-z+\ell)`$ against the same flux. Integrating in age first up to release, then by parts in $`u`$, gives the long-time value $`(\widehat\varphi/2)\Phi(-\ell)`$, in agreement with Eqs. (40) and (54) of the source.

The discrete first-hit strata evaluate these particular hard-wall quantities at grid times even for continuous collisions. In the shifted parabola the release time is $`t_a-N`$. A positive contact force at a node means the free parabola is already negative there and still descending. Such a trajectory necessarily has a sampled penetration, and its force at the node is independent of the sampled depth in the selected stratum. For the product with an earlier node require first penetration by that earlier node. The code uses the resulting conditional means. With 12 batches, 4,096 scalar Gaussian draws per time step per batch and $`d=0.05`$, at time 8 I get

| Quantity | Analytic | Sample mean | Standard error |
|---|---:|---:|---:|
| Contact mass | 0.50000 | 0.49949 | 0.00089 |
| Equal-time force correlation | 0.75000 | 0.74873 | 0.00309 |
| Lag-one force correlation | 0.23798 | 0.23818 | 0.00112 |

## Full two-time iteration and checks

Use trapezoidal quadrature for $`G`$ (both its derivative integrated in time and the inner memory). The inner integral is zero at its starting point. For the Gaussian part form the matrix $`P`$ of the trapezoidal convolution by $`G`$, zero first row, and use the factor with columns consisting of $`P\mathbf1`$ and $`P`$ applied to a Cholesky factor of $`C`$ on the positive-time subgrid. This realizes exactly $`V=P(\mathbf1\mathbf1^T+C)P^T`$. There is no added thermal noise. Each gap equation uses all earlier contacts with weight $`d`$ and an implicit half weight for the present contact. On the contact set, for $`i>j`$ the response solves

```math
(1+d/2)H_{ij}=(1-d/2)G_{ij}
  -d\sum_{j<l<i,\ I_l=1}G_{il}H_{lj}.
```

Only entries with both endpoints in contact contribute to the retarded kernel. Nonnegative $`G`$ is checked in the code. Weighted samples update the entire input triple simultaneously from zero, using common random numbers for successive updates of the same seed. Stop when all three relative Euclidean or Frobenius changes are below 0.002. The 16-evaluation safety limit was never reached.

Here are the endpoint checks at $`t=8`$. Parentheses in the table are standard errors over independent seeds, with the same units as the estimate. $`C_0,C_1`$ use lags zero and one, and $`R_1`$ uses lag one.

| Intervals | Trajectories per map | Seeds | Maps per seed | K | C₀ | C₁ | R₁ | D |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 80 | 81,920 | 4 | 5–6 | .6535 (.0044) | .3569 (.0088) | .2500 (.0046) | .2023 (.0010) | 18.69 (.32) |
| 160 | 122,880 | 5 | 5 | .6567 (.0032) | .3618 (.0085) | .2541 (.0036) | .2036 (.0006) | 19.09 (.23) |
| 240 | 92,160 | 3 | 5 | .6454 (.0034) | .3832 (.0101) | .2635 (.0016) | .2000 (.0023) | 19.35 (.18) |

For comparison, in the finite-spring first dilute term the values are $`K=0.64843,C_0=0.33700,C_1=0.20214,R_1=0.20337`$ by quadrature, with free $`D=32`$. Six independent first-hit batches on 160 intervals give $`0.64810(0.00336),0.34189(0.00382),0.20377(0.00141),0.20450(0.00100)`$ in the same kernel order. The unshifted late-contact probability bound at this horizon is $`3.17\cdot10^{-5}`$. About half the allocated first-hit trajectories have positive weight. The displacement reduction and lag-one correlation increase at finite density are well resolved. The lag-one response change alone is too small to claim. Full-array changes from the first map on the middle grid are roughly 3%, 21–24%, and 9–10% for $`K,C,R`$.

### Fresh sampling and a different change of measure

A small change with common random numbers can hide substantial statistical error. I averaged the five converged triples on the middle grid and updated that average using six **fresh** batches for each of two laws, with the same 122,880 trajectories per map.

For the second law pick a uniformly stratified node $`a>0`$ and use the same shift but unrestricted exponential $`E`$. Reject negative initial gap. Divide the pooled weight $`m`$ by the number of nodes with negative **free** gap. This is exact because the untruncated shifted measure integrates precisely the event of free penetration at $`a`$. Summing over $`a`$ then divides out its multiplicity. It has neither the first-entry criterion nor the record-increment weight.

| Fresh map | Relative K residual | Relative C residual | Relative R residual | Lag-one C |
|---|---:|---:|---:|---:|
| First entry | .00726 | .02412 | .01025 | .25487 (.00294) |
| Any penetration | .00559 | .00976 | .00471 | .25505 (.00113) |

The residuals compare the mean update with its input, normalized by the input norm. The output file also gives half the relative difference between two three-batch means as a noise diagnostic. Restricting the finest mesh to the coarse nodes and comparing the averaged fixed points gives relative differences of 0.7%, 5.5%, 1.2%. These include sampling error. The meshes support a several-percent calculation, not precision at the number of digits printed. In particular the endpoint $`C_0`$ and $`K`$ show visible scatter.

Each map requires dense matrix work of order $`m^3`$ and, per trajectory, $`O(m^2+c^3)`$ arithmetic with $`c`$ actual contact nodes. The response loop is triangular on just those nodes. Batching keeps storage quadratic. This is a finite-horizon demonstration of all three kernels beyond dilute order. The statistical and mesh checks are empirical, with no assertion of fixed-point uniqueness or of an infinite-time solution.

In [output.txt](output.txt) the endpoint vector lists $`K(8),C(8,8),R(8,8^-),C(8,7),R(8,7),K(7),C(7,7),D(8)`$. The four diagnostics following the input displacement are mean weight, mean squared weight, fraction with a contact, and mean count of contact nodes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
