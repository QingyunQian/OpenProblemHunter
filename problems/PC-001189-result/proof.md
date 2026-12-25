# [PC-1189 · Finite-shot mean-force tomography for quadratic XX chains with a boundary coupling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A sufficient regime and a simulated benchmark for a number-conserving XX chain that becomes quadratic under Jordan–Wigner. The explicit small-constant certificate assumes $`\beta\|h\|_\infty\le1`$, bounding the boundary hopping by the temperature. An additional polynomial construction treats any fixed finite bound on $`\beta\|h\|_\infty`$, with costs depending strongly on it.

At $`\beta=1`$ the zero-measurement guess $`K_0=\beta h_S`$ beats the mean fitted fidelity at all four hoppings. At $`\beta=3,t=0.72`$, mean squared-fidelity loss falls from 0.00256215 for the guess to 0.00002655 for the fit. All 32 simulated fits beat it. A boundary correlator separately excludes the guess with a simultaneous 99% error budget. Thermodynamic quantities still require scalar calibration.

I withdraw the general solution claim. Low temperatures with a growing inverse-temperature scale, interacting fermions, and hardware performance remain open. The simulation samples matched Pauli strings in independent batches. The scalar calibration is simulated by rounding exact spectral data.

## Model and compactness

Use an open number-conserving XX spin chain, written by Jordan-Wigner as $`c^\dagger h c`$ with real symmetric tridiagonal $`h`$. Let S be the first $`n`$ sites. The boundary hopping can exceed the internal ones subject to the row-sum bound. Use maximum absolute row sum $`J=\|h\|_\infty`$. For $`\beta J\le1`$ set $`b=5/4`$, $`a=\tan(b/2)<1`$. Use the submultiplicative norm $`\max_i\sum_j|M_{ij}|b^{|i-j|}`$. The global one-body operator $`\beta h`$ has weighted norm at most $`b`$.

The restricted correlation matrix is $`C=[(1+e^{\beta h})^{-1}]_S`$. Diagonalizing the global modes gives independent Bernoulli occupations and the determinant rule for all normal-ordered correlations by multilinearity. Restriction preserves that rule. Diagonalizing $`C`$ therefore gives a product of Bernoulli modes on S, which fixes the full state since the fermion monomials span its algebra. Its dimensionless entanglement Hamiltonian before scalar normalization has matrix

```math
K=2\operatorname{atanh}W,\qquad W=1-2C=[\tanh(\beta h/2)]_S.
```

The absolute Taylor series of tanh is tan by imaginary substitution. Thus $`W`$ has weighted norm at most $`a`$ and $`K`$ at most $`B=2\operatorname{atanh}a`$. Omitting entries beyond range $`l`$ costs at most $`ab^{-l}`$ and $`Bb^{-l}`$ respectively in ordinary row norm. These constants are independent of reservoir length.

## Measurements and fit

Estimate $`W`$ up to range $`l`$ by independent random Pauli bases on S. Diagonals use Z and off-diagonals use the two Jordan-Wigner strings with X or Y endpoints and intervening Zs (their half-sum up to known sign). Each matched string estimator is its observed product times $`3^{\rm length}`$ and zero on unmatched settings. For $`M=2n(2l+1)`$ an upper bound on the number of strings,

```math
N_{\rm shots}\ge 2\cdot9^{l+1}\eta^{-2}\log(2M/\delta)
```

gives simultaneous errors at most $`\eta`$ except with probability $`\delta`$ by Hoeffding. Symmetrize and zero-fill to get $`\hat W`$. Put $`e=(2l+1)\eta+ab^{-l}`$ and require $`a+e<1`$. Fit by taking $`2\operatorname{atanh}\hat W`$ and again discarding entries beyond $`l`$. Power telescoping in row norm gives

```math
\|\hat K-K\|_\infty\le d=2e/[1-(a+e)^2]+Bb^{-l}.
```

Range truncation contracts row norm. The result uses $`O(nl)`$ coefficients. For example choose $`l`$ large enough that both tails are $`O(\epsilon/n)`$ and $`\eta=O(\epsilon/[n(2l+1)])`$ with constants tuned by this displayed test. The sample bound is polynomial in $`n,1/\epsilon,\log(1/\delta)`$. For very small systems one may cap the actual measured range at $`n-1`$.

The many-body operator error is at most $`nd`$ by second quantization. The log normalizer error is at most $`nd`$ by the Gibbs variational principle. Hence relative entropy is at most $`2nd`$, trace distance at most $`\sqrt{nd}`$ by Pinsker, and squared fidelity at least $`(1-\sqrt{nd})^2`$ when $`nd<1`$. For squared fidelity $`1-\epsilon`$ use $`nd\le\epsilon^2/4`$, still polynomial.

## Thermodynamic budgets

Let $`g=\log Z_{SR}-\log Z_R`$ with independent calibration errors $`e_0,e_1`$ for $`g,g'`$. In this benchmark the separate calibrations are explicit by subtracting sums of $`\log(1+e^{-\beta E_j})`$ and their derivatives over the known global and bare reservoir one-body spectra. They can also be supplied externally. Then the operator error of $`H^*=(-\log\rho_S-g)/\beta`$ is at most $`A=(2nd+e_0)/\beta`$. Equilibrium mean-force internal energy $`-g'`$ and entropy $`g-\beta g'`$ have errors at most $`e_1,e_0+\beta e_1`$ in natural units. State entropy, if wanted separately, has error at most $`2nd+2\sqrt{nd}\|\log\rho_S\|`$ with $`\|\log\rho_S\|\le n(\log2+2B)`$.

For a sudden change only in $`H_S`$ followed by re-equilibration, inclusive driving work is $`\operatorname{tr}\rho_i\Delta H_S`$ with error at most $`2\sqrt{nd_i}\|\Delta H_S\|`$. Under the alternative effective quench convention $`\operatorname{tr}\rho_i\Delta H^*`$ the error is at most $`A_i+A_f+2\sqrt{nd_i}\|\Delta H^*\|`$, with the last norm upper bounded by the fitted norm plus $`A_i+A_f`$. Define heat by the chosen first law $`\Delta U-W`$ and add both endpoint derivative errors to the work allowance. These checks specify sufficient accuracies without silently identifying work conventions.

## Boundary benchmark

For one retained spin and one reservoir spin, set $`\beta=1`$, diagonal $`(v,-v)`$ and hopping $`t`$. The exact $`K`$ is $`2\operatorname{atanh}(v\tanh(E/2)/E)`$ with $`E=\sqrt{v^2+t^2}`$. At $`v=0.3,t=0.7`$ it is about 0.28827 rather than 0.3. This lies on the boundary of the certified temperature range and is recoverable from one marginal. The following checks also exercise a chain of arbitrary retained length by the sine transform of a uniform chain.

## Context and sources

This combines EHT (2009.09000), the boundary question for mean force (2311.10427) and the quench conventions discussed in 2502.19418. The quantitative contribution is an end-to-end sufficient regime including noisy randomized readout, a finite-range logarithm fit and independent free-energy errors.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189) · [arXiv 2009.09000](https://arxiv.org/abs/2009.09000) · [arXiv 2311.10427](https://arxiv.org/abs/2311.10427) · [arXiv 2502.19418](https://arxiv.org/abs/2502.19418)

## Additional analysis for the revision

### An actual finite-shot comparison

Take $`\beta=1`$ with onsite energies $`0.1(-1)^i`$ for $`i=0,\dots,7`$, internal hoppings $`0.18`$ and hopping $`t`$ across the cut. Retain sites zero through three. Use all distances on these four sites. For each of 16 strings use a fresh batch of $`N=2\,000\,000`$ random product settings. This costs $`32\,000\,000`$ preparations per fit. With $`b=3^{\mathrm{length}}`$ the number of matches is binomial with parameters $`N,1/b`$. Conditional on $`m`$ matches, the positive signed products are binomial with parameters $`m,(1+W_{ij})/2`$. This uses the conventional sign taking the endpoint string to the negative hopping correlation. Particle number symmetry and reality make both signed endpoint means equal to $`W_{ij}=-2C_{ij}`$ for $`i\ne j`$. The diagonal estimator measures $`Z`$. The reported estimate is $`b(2m_+-m)/N`$, averaged over the two strings off diagonal. Using independent batches makes this count sampler exact in distribution without simulating unused observables. Seeds are 6418 through 6421, one stream per hopping.

Each score has variance at most $`b`$ and centered absolute value at most $`b+1`$. Scalar Bernstein and a union bound with $`x=\log(32/0.01)`$ give entrywise allowances $`\sqrt{2bx/N}+2(b+1)x/(3N)`$. Taking the largest row sum of allowances gives $`e<0.054108`$. There is no truncation tail. In spectral norm $`\|W\|\le\tanh(1/2)`$, hence $`\|\widehat K-K\|\le d=2e/[1-(\tanh(1/2)+e)^2]<0.14753`$ by the power argument. The original row-norm statement uses a different constant. The test reports the actual row error, which upper bounds the fitted spectral error.

For the squared fidelity one gets a useful stronger bound. Write $`L(K)=\mathrm{Tr}\log(1+e^{-K})`$. Its second directional derivative in direction $`D`$ is at most $`\|D\|_F^2/4`$. In an eigenbasis, differentiate the trace once, then differentiate $`f'(K)`$ for $`f(x)=\log(1+e^{-x})`$. Each squared entry is multiplied by a divided difference of $`f'`$, bounded by $`\sup f''=1/4`$ including coincident eigenvalues. This matrix derivative follows by differentiating powers and approximating $`f'`$ and its first derivative on a compact spectral interval by polynomials. Thus the midpoint gap of $`L`$ is at most $`\|D\|_F^2/32`$. The root fidelity dominates the trace of the product of the two square roots, which by Golden–Thompson dominates the partition function at the midpoint divided by the geometric mean. Consequently

```math
F_{\rm sq}\ge\exp(-\|\widehat K-K\|_F^2/16)\ge\exp(-nd^2/16)>0.99457.
```

The 99% probability applies to a single fit. Neither the union bound nor the confidence level is being asserted simultaneously for all 128 fits.

For the exact comparison write $`U=e^{-K/2}`$, $`V=e^{-\widehat K}`$. Squared fidelity equals $`\det(I+\sqrt{UVU})^2\exp[-L(K)-L(\widehat K)]`$. Indeed second quantization multiplies on each exterior power, preserves positive square roots and traces to $`\det(I+M)`$ on the full Fock space. The scalar in $`K_S`$ is $`L(K)`$. For the $`H^*`$ operator error sum the positive or negative eigenvalues of the fitted one-body difference and include the scalar shift, taking the larger absolute value.

| $`t`$ | maximum row error | minimum squared fidelity | maximum operator error in $`H^*`$ | error in internal energy | error in thermodynamic entropy |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.039025 | 0.99987884 | 0.035803 | 0.0002081 | 0.0004176 |
| 0.18 | 0.034638 | 0.99991020 | 0.028738 | 0.0001661 | 0.0003365 |
| 0.45 | 0.033240 | 0.99994774 | 0.028621 | 0.0004256 | 0.0001130 |
| 0.72 | 0.029574 | 0.99995869 | 0.024200 | 0.0001958 | 0.0001185 |

The [full output](revision_output.txt) gives the first reconstructed matrix and exact matrix at each hopping. Independent rounding of $`g,-g'`$ to the nearest 0.001 gives error budgets 0.0005 in energy and 0.001 in entropy, constant across shots. The operator guarantee is $`2nd+0.0005<1.181`$. The portable guarantee is conservative. The shots do not identify the scalar calibration.

### Beyond the small row-norm regime

Fix $`0<J_0<\infty`$ with $`\beta\|h\|_\infty\le J_0`$. Put $`u=\tanh(J_0/2)<1`$. The function $`\tanh(J_0 z/2)`$ is analytic on and inside a Bernstein ellipse of parameter $`R>1`$ with $`(R-R^{-1})/2<\pi/J_0`$. Call its maximum absolute value there $`M`$. Substitute $`z=(w+w^{-1})/2`$ and bound Laurent coefficients on $`|w|=R`$ and $`1/R`$ by Cauchy's formula. Truncation to powers from $`-l`$ to $`l`$ gives a degree-$`l`$ polynomial in $`z`$ with error at most $`2MR^{-l}/(R-1)`$ by symmetry. The polynomial of $`\beta h/J_0`$ has bandwidth $`l`$. Applying this at degree $`k-1`$ bounds each distance-$`k`$ matrix element of $`W`$ by $`2MR^{1-k}/(R-1)`$. The spectral error from deleting distances above $`l`$ is therefore bounded by $`4MR^{1-l}/(R-1)^2`$ by row sums. This bound is independent of the reservoir size.

Add $`(2l+1)\eta`$ for shots. Choose total error $`e`$ so that $`u+e\le v=(1+u)/2`$. Then use the Taylor polynomial of $`2\operatorname{atanh}`$ up to degree $`2r+1`$ on that banded estimate. The fitted matrix has bandwidth at most $`(2r+1)l`$ and spectral error at most

```math
2e/(1-v^2)+2v^{2r+3}/[(2r+3)(1-v^2)].
```

For target one-body error $`\tau`$ choose $`e`$ of order $`\tau`$ with a sufficiently small constant, $`l,r`$ of order $`1+\log(1/\tau)`$ and $`\eta`$ of order $`e/(2l+1)`$. This gives polynomial shot cost and $`O(n(1+\log(1/\tau))^2)`$ coefficients at fixed $`J_0`$. The preceding thermodynamic estimates use only the spectral error after fitting. In the state entropy estimate one may use $`\|K\|\le J_0`$. The constants need not stay polynomial as $`J_0`$ grows.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189) · [arXiv 2009.09000](https://arxiv.org/abs/2009.09000) · [arXiv 2311.10427](https://arxiv.org/abs/2311.10427) · [arXiv 2502.19418](https://arxiv.org/abs/2502.19418)


## A no-measurement control and a resolvable boundary

[arXiv:2409.17953](https://arxiv.org/abs/2409.17953), Theorem 5 and supplementary Theorem 21, already provides polynomial single-copy tomography of mixed free-fermionic states, including a single-qubit Pauli variant following Theorem 21. It covers these reduced states at any coupling and temperature. Here the narrower additions are control of the spatial range of the logarithm at bounded temperature ratio, propagation to the mean-force Hamiltonian and calibrated thermodynamic errors, and a comparison against the isolated system.

Store the one-particle Hamiltonian in units of temperature. Thus the no-measurement control $`K_0=\beta h_S`$ uses the isolated four-site block, while the reference $`K`$ is obtained from the covariance of the full Gibbs state restricted to that block. Both use their own many-body Gibbs normalization. The table uses $`1-F`$ where $`F`$ is **squared** Uhlmann fidelity. Compare to the same exact reduced state each time.

| $`\beta`$ | $`t`$ | isolated loss | mean fitted loss | worst fitted loss | fit wins |
|---:|---:|---:|---:|---:|---:|
|1|0|0|0.00002812|0.00012116|0/32|
|1|0.18|0.0000000332|0.00002304|0.00008980|0/32|
|1|0.45|0.000001255|0.00002159|0.00005226|0/32|
|1|0.72|0.000007737|0.00002046|0.00004131|3/32|
|3|0.72|0.002562151|0.00002655|0.00009887|32/32|

The fifth condition multiplies **all** Hamiltonian parameters by three in the Gibbs exponent without changing the physical couplings. It uses seed 6422, the same 16 batches and the same shot budget. It falls outside the earlier small-constant certificate. No $`\beta=1`$ fidelity floor is imported into this case. Where the run prints thermodynamic errors for this row the operator and energy are dimensionless $`\beta H^*`$ and $`\beta U`$. The [combined output](output.txt) includes the guess loss next to every trial. High fidelity alone in the four warm cases would obscure that omitting the reservoir works as well or better on average.

A separate, fit-independent diagnostic at $`\beta=3`$ uses the nearest bond at the retained end, $`W_{23}`$ in zero-based indexing. The guess gives 0.25596926 and the reference 0.19160163. For a simultaneous test of the two signed strings at all three nearest-neighbor bonds in each of 32 cold experiments use $`x=\log(384/0.01)`$ and $`b=9`$ in the Bernstein radius above. The average of the two has the same valid radius. The smallest observed absolute discrepancy from the guess minus this radius exceeds 0.04. The exact model helped identify this interface diagnostic. The budget covers selection among all three adjacent bonds. With this 99% simultaneous coverage the discrepancy of the population means is at least 0.04. Since the averaged signed observable has norm at most one, the trace distance is at least 0.02. The inequality $`D_{\rm tr}\le\sqrt{1-F}`$ then gives no-data loss at least 0.0004. This last statement is a test against the isolated-system guess. The comparison of losses for the fitted states above uses knowledge of the simulator, with no general cold-state confidence claim.
