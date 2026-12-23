# Tail-spin localization throughout the sub-avalanche interval via a two-resolvent estimate

Milestone 2 on the original Quantum Sun Hamiltonian. The argument treats every $`0<\alpha<1/\sqrt2`$ and any fixed bath.

For $`r=\sqrt2\,\alpha<1`$, the expected eigenbasis average of the probability outside the best tail configuration from site $`\ell`$ is at most $`C\ell^2 r^\ell`$, uniformly in the final size. This proves (L), including the entire interval above 1/2 below the proposed avalanche threshold. For $`2r<1`$ we also obtain a version uniform over eigenvectors.

## A weighted resolvent estimate

Use $`\|T\|_2^2=\operatorname{Tr}T^*T`$ and $`\|T\|_{\rm av}^2=\|T\|_2^2/d`$ in dimension $`d`$. At addition of spin $`k`$ let

```math
A=\operatorname{diag}(H_{k-1}+h,H_{k-1}-h),\quad H=A+V,\quad
 V=\begin{pmatrix}0&W\\ W^*&0\end{pmatrix},\quad d=2^k.
```

Condition on the past and the new coupling coefficient, so $`W`$ is fixed with $`\|W\|\le C\alpha^k`$ and $`h`$ is uniform on $`[-1/2,1/2]`$. Constants may depend on the fixed bath and $`\alpha`$. Write $`a_i,u_i`$ for the product eigenpairs of $`A`$, $`b_j,v_j`$ for eigenpairs of $`H`$. For $`0<\eta\le1`$ we prove

```math
\mathbb E_h\,d^{-1}\sum_{ij}|\langle u_i,v_j\rangle|^2
 \min(1,|a_i-b_j|^2/\eta^2)
 \le C\alpha^{2k}\eta^{-1}\log^2((C+k)/\eta). \tag{1}
```


For $`z=x+i\eta`$ set $`G=(A-z)^{-1}`$, $`G'=(H-z)^{-1}`$, $`D=|G|^{1/2}`$ and $`T=DVD`$. Pointwise,

```math
\eta^2\|G'-G\|_2^2\le C\|T\|_2^2 .
```

Indeed $`G=DUD`$ for a unitary $`U`$. Spectrally split the Hermitian $`T=T_s+T_b`$ at absolute value $`1/2`$. The resolvent $`G_s`$ of $`A+D^{-1}T_sD^{-1}`$ equals $`D(U^*+T_s)^{-1}D`$. Its difference from $`G`$ has Hilbert–Schmidt norm at most $`2\|T_s\|_2/\eta`$ by the inverse identity. The remaining difference $`G'-G_s`$ has rank at most $`\operatorname{rank}T_b\le4\|T_b\|_2^2`$ and norm at most $`2/\eta`$ by self-adjointness. This split may depend on $`z`$.

Integrate with $`dx/(2\pi\eta)`$. On expanding in the mixed eigenbases, the scalar integral on the left for each pair is

```math
\int_{\mathbb R}\left|\frac{\eta}{a-x-i\eta}-\frac{\eta}{b-x-i\eta}\right|^2\frac{dx}{2\pi\eta}
 =\frac{(a-b)^2}{(a-b)^2+4\eta^2}
```

by the Cauchy kernel convolution identity, dominating one fifth of the cutoff in (1). The right side before integration is a sum of terms

```math
2|W_{pq}|^2\big[(E_p+h-x)^2+\eta^2\big]^{-1/2}\big[(E_q-h-x)^2+\eta^2\big]^{-1/2},
```

in the old eigenbasis. Its energies are bounded by $`C+k`$ by the triangle inequality. On $`|x|\le 2(C+k+1)`$ change variables from $`(x,h)`$ to the two linear detunings, with absolute Jacobian 2. Enlarging to a square of side $`O(C+k+1)`$ gives at most $`C\log^2((C+k)/\eta)`$ for the integrated product of denominators inverted. Outside, use $`O(x^{-2})`$ and the original unit field interval. Now $`\sum |W_{pq}|^2\le d C\alpha^{2k}`$, proving (1). The off-diagonal block structure is crucial for this change of variables.

## Propagating estimators

Choose $`\eta_k=(\alpha/\sqrt2)^k`$ so that $`2^k\eta_k=\alpha^{2k}/\eta_k=r^k`$. Define

```math
\chi_k(x)=\max(0,1-\operatorname{dist}(x,\operatorname{spec}H_{k-1}+h)/\eta_k).
```

It is one on the plus spectrum. Each minus energy has conditional probability at most $`2^{k-1}\eta_k`$ of lying in its nonzero support by a union bound, since the relative shift is $`2h`$. Internal level spacings are irrelevant.

For each added spin $`i`$ define real functions inductively,

```math
f_{k,k}=2\chi_k-1,\qquad
 f_{i,k}(x)=\chi_k(x)f_{i,k-1}(x-h)+(1-\chi_k(x))f_{i,k-1}(x+h),\quad i<k.
```

All values lie in $`[-1,1]`$. Their Lipschitz constants are at most $`2\sum_{l=i}^k\eta_l^{-1}\le C/\eta_k`$ by separating the change in weights and arguments. Thus (1) bounds the expected squared normalized norm of $`f_{i,k}(H)-f_{i,k}(A)`$ by $`C k^2 r^k`$ via the mixed-basis formula. This is pointwise in the choice of function before averaging, so its dependence on $`h`$ causes no problem.

On product eigenvectors $`f_{i,k}(A)`$ agrees with $`f_{i,k-1}(H_{k-1})\otimes I`$ (with the natural ordering) for $`i<k`$, or with $`Z_k`$ for $`i=k`$, except on the close minus levels just counted. There the pointwise error is at most two. Hence the expected squared normalized error of **one entire update** is at most $`C k^2 r^k`$, uniformly in $`i`$. Tensoring by subsequent identities preserves the normalized norm. Minkowski's inequality in probability and matrix space yields

```math
\left(\mathbb E\|Z_i-f_{i,n}(H_n)\|_{\rm av}^2\right)^{1/2}
 \le C\sum_{k=i}^n k r^{k/2}\le C' i r^{i/2}. \tag{2}
```

This compares operators throughout, with no intermediate projective measurements.

## Joint tail conclusion

For eigenvector $`\psi_j`$ predict spin $`i`$ by the sign of $`f_{i,n}(E_j)`$, breaking ties positively. On an incorrect outcome the difference between the measured sign and the scalar predictor has magnitude at least one. The failure probability is bounded by $`\|(Z_i-f_{i,n}(H_n))\psi_j\|^2`$. Since the physical spins commute, use a union bound over the entire tail. Averaging (2) proves

```math
\mathbb E\,2^{-n}\sum_j\Big(1-\max_\sigma\langle\psi_j,P_{\sigma_{\ge\ell}}\psi_j\rangle\Big)
 \le C\sum_{i=\ell}^n i^2 r^i\le C'\ell^2 r^\ell
```

for $`\ell>n_B`$. Markov proves (L). The average estimate holds for any orthonormal eigenbasis.

Two consequences clarify the strength. First, for $`2r<1`$ the one-step operator norm is at most $`2^{k/2}`$ times the normalized norm at **that step**, and extending by identities preserves operator norm. The same summation with $`2r`$ gives the bound $`C\ell^2(2r)^\ell`$ even for the expected supremum over final sizes and eigenvectors under the natural joint coupling, by bounding every finite telescoping sum by the infinite sum of error norms. Second, throughout $`r<1`$ the expected eigenbasis-average entanglement entropy of the entire tail against its complement tends to zero. Subadditivity and dephasing bound it by the sum of binary entropies of the spin error probabilities. Jensen and (2) bound this by $`\sum_{i\ge\ell}h_{\rm bin}(Ci^2r^i)`$ for all sufficiently large $`\ell`$, which tends to zero.

## Context and sources

De Roeck and Hannani prove a stronger type of uniform localization at small coupling. The step here is to transport spectral estimators of individual spins in normalized Hilbert–Schmidt norm, with an averaged resolvent estimate that is quadratic in the added coupling. No earlier Commons solution was located.

[Proposal #5276](https://github.com/OpenRSI-Foundation/physics-commons/issues/5276) · [arXiv 2506.13511](https://arxiv.org/abs/2506.13511)
