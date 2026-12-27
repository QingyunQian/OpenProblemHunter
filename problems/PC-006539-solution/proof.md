# Benchmarking the local exchange approximation for quadratic response at finite temperature

**Attribution and scope.** $`X`$ below is the established density-functional form of the quadratic response with a third functional derivative of the exchange-correlation free energy, evaluated here at the zero-temperature local-density exchange value of that kernel. [Eq. (44) of arXiv:2512.07457](https://arxiv.org/pdf/2512.07457) writes the structure for equal incoming wavevectors. See also the [finite-temperature LDA calculations](https://arxiv.org/pdf/2201.01623) using Perdew–Zunger and the ground-state LDA studies of [Nagao et al.](https://doi.org/10.1103/PhysRevLett.90.035501) and [Porter, Ashcroft and Chester](https://doi.org/10.1103/PhysRevB.81.224113) identified in [Svensson et al., references 9 and 128](https://arxiv.org/pdf/2604.15934). Those studies need not use this particular hybrid choice of linear and nonlinear inputs. My contribution is to test this known approximation on the $`r_s=3.23`$, $`T/T_F=1`$ data with unequal legs, box uncertainties and a canonical finite-cell control.

The term fixed by Dirac exchange reduces the mean absolute error of the screened approximation about fivefold on the first four shells of the 14-electron reweighting benchmark. This is a *hybrid* approximation: it uses the measured linear local field and an analytic nonlinear vertex. The exchange term is a proxy for a finite-temperature nonlocal vertex, not an exact thermal functional.

## Approximation

Use Hartree atomic units. Put $`r_s=3.23`$, $`k_F=(9\pi/4)^{1/3}/r_s`$, $`n=k_F^3/(3\pi^2)`$ and $`T=k_F^2/2`$ in energy units. Let



```math
(\mathbf q_1,\mathbf q_2,\mathbf q_3)=
 (\mathbf k_1,\mathbf k_2,-\mathbf k_1-\mathbf k_2)
```



be three nonzero external legs. Use the symmetric quadratic kernel (coefficient of $`V(\mathbf k_1)V(\mathbf k_2)`$ in an **ordered** convolution, so for distinct input modes both orders occur). Write $`L_j=\chi_0^{(1)}(q_j)T/n`$ and $`Q=\chi_0^{(2)}T^2/n`$. Define



```math
\epsilon_j=1-\frac{4\pi n}{T q_j^2}(1-G_j)L_j,\qquad
 B=\frac{Q}{\prod_j\epsilon_j},\qquad
 X=B+\frac{2}{9\pi k_F}\prod_j\frac{L_j}{\epsilon_j}.
```



$`B`$ is [Svensson et al., Eq. (24)](https://arxiv.org/pdf/2604.15934), in units $`n/T^2`$, and $`X`$ is the local exchange estimate in the same units. There is no fit to any quadratic data.

To fix the normalization of the known identity, expand the effective external potential around the uniform state with linear part $`V+4\pi(1-G)\delta n/q^2`$, and second-order term $`\tfrac12 K(\delta n)^2`$ in real space. Use the quadratic-order expansion of the ideal density in this potential. Solving the linear equation gives incoming effective fields $`V_j/\epsilon_j`$ and densities $`\chi_0^{(1)}(q_j)V_j/\epsilon_j`$. At second order the same linear feedback on the outgoing density divides both sources by $`\epsilon_3`$. This gives $`B`$ plus the product of three screened linear responses times $`K/2`$ before nondimensionalization. It is the second density derivative of the **potential**, independent of the already included first derivative in the reference expansion. In the notation of the cited equal-input equation the extra coefficient inside the square brackets is the symmetrized kernel. Here the Taylor factor $`1/2`$ is explicit and $`K`$ denotes the unscaled potential derivative. Factoring the product of the three interacting linear responses out of $`B`$ leaves the ideal quadratic response divided by the three ideal linear responses.

Take $`K=d^2(-k_F/\pi)/dn^2=2k_F/(9\pi n^2)`$ at the reference density, so $`Kn^2/T=4/(9\pi k_F)`$. The three linear factors are negative. The added term reduces a positive $`B`$. This prescription retains permutation symmetry and is compatible locally with adding a cubic free-energy term $`K\int(\delta n)^3/6`$ to the reference quadratic functional. It need not reproduce the exact compressibility derivative. In particular it neglects thermal and gradient corrections to $`K`$ and its correlation part. Its utility here is tested at the requested nonzero temperature.

## Avoiding the nearly collinear singularity

For a direct static evaluation let $`S_j=q_j^2/k_F^2`$ and $`f(x)=(1+e^{x-\nu})^{-1}`$ with $`\nu`$ fixed by $`3\int_0^\infty p^2f(p^2)\,dp=1`$. A convenient simplex formula is



```math
\begin{aligned}
 L_j &=3\int_0^\infty p^2 dp\int_0^1 f'(p^2+t(1-t)S_j)\,dt,\\
 Q &=3\int_0^\infty p^2 dp\int_{x,y\ge0,\ x+y\le1}
       f''(p^2+xyS_1+yzS_2+zxS_3)\,dx\,dy,\quad z=1-x-y .
 \end{aligned}
```



Indeed the perturbation expansion of the matrix function $`f((H_0+V)/T)`$ has one first divided difference for a single insertion and one second divided difference for each ordered pair. The latter samples free energies at momenta $`\mathbf p,\mathbf p+\mathbf k_1,\mathbf p+\mathbf k_1+\mathbf k_2`$ in common units. Integrating the appropriate derivative over the unit segment or simplex gives the divided difference (simplex area $`1/2`$). Complete the square in the convex combination of energies and translate momentum to obtain these formulas. Reversing the two insertions gives the same integral. This procedure includes repeated energies without a special pole prescription. For independent work on the ideal kernel see [the finite-temperature study](https://arxiv.org/abs/2609.29257).

## Data and comparison

Use [Svensson et al., Rossendorf Data Repository, v1](https://doi.org/10.14278/rodare.4756), the published response tables, at 50 imaginary-time slices. [extract.py](extract.py) selects the reweighting and imaginary-time-correlation (ITCF) tables with their **own** linear $`G`$ estimates. Round vector components to the reciprocal-cell indices $`\mathbf u,\mathbf v`$ with



```math
\Delta q/k_F=\frac{2\pi}{(3\pi^2N)^{1/3}},\qquad
 \mathbf k_1=\Delta q\,\mathbf u,\quad \mathbf k_2=\Delta q\,\mathbf v.
```



Keep all finite entries where each of $`a=|\mathbf u|^2,b=|\mathbf v|^2,c=|\mathbf u+\mathbf v|^2`$ is in $`1,\ldots,4`$. Use the four tabulated linear shell values directly. Small rounding differences in the table are removed by the grid formula. At $`N=14`$ the first shell is at $`.84268 k_F`$ and the last at $`1.68536 k_F`$. The cosine of the angle is $`(c-a-b)/(2\sqrt{ab})`$. No zero wavevector or interpolation to inaccessible longer wavelengths is used.

Examples from the 14-electron reweighting set in the units of the table headers, including estimates of one standard deviation:

|$`(a,b,c)`$|cosine|PIMC|$`B`$|$`X`$|
|---|---:|---:|---:|---:|
|1,1,4|1|.03654 ± .00079|.04448|.03690|
|1,1,2|0|.03009 ± .00073|.03593|.02910|
|1,2,1|−.7071|.02944 ± .00077|.03593|.02910|
|1,2,3|0|.05352 ± .00091|.06307|.05231|
|1,3,2|−.5774|.05258 ± .00089|.06307|.05231|
|2,2,2|−.5|.06835 ± .00107|.08170|.06774|
|2,2,4|0|.08772 ± .00109|.10073|.08524|
|3,3,4|−.3333|.12027 ± .00122|.13545|.11661|

All entries and errors appear in [output.txt](output.txt). For instance reweighting row 7, a reversal of a leg assignment in the 1,1,4 geometry, is **worse** with $`X`$: data .04078, $`B=.04448`$, $`X=.03690`$. Different permutations are reported as separate measured rows, not assumed statistically independent.

|$`N`$, method|rows|mean absolute error $`B`$|mean absolute error $`X`$|improved|robust rows|
|---|---:|---:|---:|---:|---:|
|14, reweighting|12|.010179|.001951|11|8|
|14, ITCF|12|.009105|.002955|12|10|
|20, reweighting|11|.007772|.004408|8|0|
|34, reweighting|10|.009837|.008073|8|0|

### Uncertainty

Allow every measured $`G`$ and quadratic estimate $`y`$ to move by $`3.5`$ reported standard deviations. Under marginal Gaussian error estimates this is a simultaneous box with nominal coverage above 97% by a union bound over $`16+45=61`$ scalars. The deterministic box comparison needs no distributional assumption. Raw correlations between legs and between $`G`$ and $`y`$ are not needed. Selection and model exploration were not blinded. The box tests sensitivity of the reported comparisons and does not correct for model selection or unknown simulation bias.

On these boxes $`B>X>0`$ and $`X/B=r`$ is independent of $`G`$. Both grow in each $`G`$ while all dielectric factors stay positive. Set $`B_{\min},B_{\max}`$ from opposite corners and let $`Y`$ be the upper limit on $`y`$. A row is robust if $`Y<(1+r) B_{\min}/2`$. For a stronger aggregate check minimize $`|B-y|-|rB-y|`$. At fixed $`B`$ its minimum in $`y`$ is attained at $`Y`$. As a function of $`B`$ at that $`Y`$ it decreases up to $`Y`$ and increases thereafter. Therefore clip $`Y`$ to $`[B_{\min},B_{\max}]`$ to select the worst $`B`$. Averaging these lower bounds gives improvements of **at least .00030 and .00199** on the 14-electron reweighting and ITCF sets, respectively, within these boxes up to numerical quadrature precision. For the two larger cells the box does not establish an improvement. In particular the extremely noisy $`N=34`$ results cannot resolve the vertex precisely.

### Finite-cell control

A finite canonical ideal gas provides a second baseline on exactly the same grid. Keep the inferred *interacting* linear responses $`L_j/\epsilon_j`$ fixed and substitute $`Q_N/\prod L_{j,N}`$ for $`Q/\prod L_j`$ in $`B=(Q/\prod L_j)\prod(L_j/\epsilon_j)`$. This isolates changes of ideal vertex, leaving the linear calibration and exchange correction identical for each comparison.

For $`m=N/2`$ electrons of each spin, $`d=(\Delta q/k_F)^2`$ and dimensionless plane-wave energies $`E_\ell=d|\ell|^2`$, use



```math
Z_0=1,\quad j Z_j=\sum_{l=1}^j(-1)^{l-1}Z_{j-l}\sum_{\ell\in\mathbb Z^3}e^{-l E_\ell},\quad
 f_m(E)=\sum_{l=1}^m(-1)^{l-1}\frac{Z_{m-l}}{Z_m}e^{-lE}.
```



These are the coefficients of $`\prod_\ell(1+t e^{-E_\ell})`$ via logarithmic differentiation and the corresponding occupation numerator. The one-particle density operator is this polynomial in the Boltzmann operator. Derivatives of $`Z_j`$ at first order vanish for nonzero momentum insertions by translation symmetry, and derivatives at second order multiplying an unperturbed diagonal operator do not contribute at nonzero output. Thus apply the same divided differences with $`f_m`$, replacing the continuum integral by $`\sum_\ell/m`$ and **retaining** the shift of the lattice inside the Gaussian. For simplex weights $`(x,y,z)`$ this shift is $`y\mathbf u+z(\mathbf u+\mathbf v)`$ in grid units. Cartesian factorization reduces each sum to three one-dimensional sums. Inversion plus an integer translation maps the two possible input orders to one another.

The 14-electron reweighting MAEs now change from .009794 to .002216 with the vertex, and ITCF from .008720 to .003260. The improvement survives. This is a finite-size sensitivity test, not an extrapolation of the interacting three-point kernel. The largest shell and several ITCF entries still show significant residuals. Neither the model nor these data settle the thermodynamic $`q\to0`$ limit.

[check.py](check.py) compares continuum Gauss–Legendre orders 20 and 30 on the segment or mapped triangle, with 86 and 112 points radially through $`p=8`$ (exponential tails), and canonical orders 24 and 32 with integer cutoffs 14 and 16 per axis. Ideal responses agree within $`10^{-8}`$ in these tests. This is numerical convergence evidence. The quoted statistical comparisons use the archived uncertainties, without claiming they bound Trotter, extraction or finite-cell systematics.

### Sensitivity to repeated geometries and to the kernel

An estimator that counts all published rows can give some triangles more influence through permutations. I also average **absolute errors** within each sorted triple $`(a,b,c)`$, then give each distinct triple equal weight. This leaves six shapes at $`N=14`$. The following entries give baseline and exchange MAEs followed by the conservative lower bound on their difference from the simultaneous box.

|method|ideal input|baseline|exchange|lower bound|
|---|---|---:|---:|---:|
|reweighting|continuum|.010419|.001945|.000388|
|ITCF|continuum|.009335|.002989|.002122|
|reweighting|canonical|.010024|.002246|−.000352|
|ITCF|canonical|.008940|.003305|.001340|

The central improvement survives both changes. The **box guarantee** for reweighting does not survive the canonical substitution. A negative lower bound is inconclusive because rowwise minima may demand incompatible values of shared inputs.

As an additional diagnostic multiply $`K`$ by $`t`$ without changing the baseline. On the continuum-input shape average at $`t=.8`$ the box bounds exceed .00281 and .00446 respectively. The gain at any fixed data vector is concave in $`t`$ by convexity of absolute error, so interpolation of the positive lower bounds at .8 and 1 proves a positive box bound over that whole interval. At 1.2 both lower bounds are negative. This stress test illustrates what is sensitive to the approximation. I keep the unscaled exchange value in every primary comparison.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
