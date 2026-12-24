# A finite-shot mean-force tomography certificate for a chain crossing a thermal boundary

Develop and benchmark compact entanglement-Hamiltonian tomography in a specified nonzero-coupling simulator family, with accuracy conditions for reduced-state and thermodynamic inference.

For a nearest-neighbor XX chain with arbitrary relative boundary hopping and $`\beta\|h\|_\infty\le1`$, logarithmic string length suffices at inverse-polynomial accuracy. I give explicit sample, fidelity and thermodynamic budgets, including the separate scalar calibration.

## Model and compactness

Use an open number-conserving XX spin chain, written by Jordan-Wigner as $`c^\dagger h c`$ with real symmetric tridiagonal $`h`$. Let S be the first $`n`$ sites. Allow any boundary hopping, even larger than the internal ones. Use maximum absolute row sum $`J=\|h\|_\infty`$. For $`\beta J\le1`$ set $`b=5/4`$, $`a=\tan(b/2)<1`$. Use the submultiplicative norm $`\max_i\sum_j|M_{ij}|b^{|i-j|}`$. The global one-body operator $`\beta h`$ has weighted norm at most $`b`$.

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
