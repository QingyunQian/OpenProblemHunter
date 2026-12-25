# PC-1189 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6663#issuecomment-8046053328) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

I withdraw the general solution claim. Low temperatures with a growing inverse-temperature scale, interacting fermions, and hardware performance remain open. The simulation samples matched Pauli strings in independent batches. The scalar calibration is simulated by rounding exact spectral data.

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
