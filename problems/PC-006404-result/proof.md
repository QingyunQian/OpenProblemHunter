# A fourth-order correction for mesoscopic overlap reweighting with explicit finite-volume error

I address the finite-volume comparison of a uniform field with a Gaussian random field, for same-field and cross-field overlaps. Predicting fixed-field state changes without exponentially rare input data remains open.

With $u=\beta H$, the Gaussian comparison admits the signed correction $-u^4\sum_i E\partial_i^4 A(ug)/12$ with absolute error bounded by $C_6N|u|^6+C_8N^2|u|^8$. The fixed-field formula is an exact reweighting identity with a conditional interpolation bound.

## Two functions from one prescription

Let $`G`$ be the zero-field Gibbs law in a periodic sample, $`b=\beta h`$ and $`u=\beta H=b/\sqrt N`$. For an arbitrary test of modulus at most one put $`F=f(q_{12})`$ for the same-field question and $`F=f(|q_{12}|)`$ for the cross question. Tilt respectively both replicas or just the second, writing $`T`$ for that index set, $`r=|T|`$, and $`X_i=\sum_{a\in T}\sigma_i^a`$. Use

```math
A(z)=\frac{G^{\otimes2}(F\exp(\sum_i z_i X_i))}
 {G^{\otimes2}(\exp(\sum_i z_i X_i))}.
```

Expectations below include the disorder. For independent uniform signs $`\xi_i`$ the exact prediction is $`\mathbb E A(u\xi)`$, since the simultaneous spin gauge leaves both overlaps invariant and the signs on the transformed bonds still have the product law conditionally on $`\xi`$. The denominator stays inside the expectation.

## From vanishing to mesoscopic fields

For independent standard normals $`g_i`$ set $`A_G=\mathbb E A(ug)`$. The following two formulas are uniform in the box and the choice of test:

```math
|\mathbb E A(u\xi)-A_G|\le C_4 N |u|^4,
```


```math
\mathbb E A(u\xi)=A_G-\frac{u^4}{12}\sum_i\mathbb E \partial_i^4 A(ug)
 + O(C_6 N|u|^6+C_8 N^2 |u|^8).
```

Here and below one may take the absolute error in the second line at most the displayed sum with $`C_k=100^k(k!)^2`$. For any mixed partial of order $`k`$, its value is the joint cumulant under the tilted pair law of $`F`$ and the $`k`$ specified $`X`$ variables, allowing repetitions. This follows by differentiating the log generating function once in a source on $`F`$. The partition formula bounds its modulus by $`2^k\sum_{\pi\in\mathcal P_{k+1}}(|\pi|-1)!`$, well within these constants (also for complex tests by linearity).

Replace the signs successively. Expand in the active coordinate about zero to order three for the first bound and five for the second. The sole discrepancy through degree five is $`(1-3)/4!=-1/12`$. The order-six remainder uses moments $`1,15`$. In that fourth derivative, inserting the missing Gaussian coordinate costs at most a second derivative bound times $`u^2/2`$ after averaging. Replacing the remaining signs there by Gaussians costs at most $`N`$ times a fourth-order comparison using derivatives through order eight. This gives the stated errors, including the sign.

Here is how to evaluate the formulas from response data. Conditional on any list of zero-field replicas the Gaussian energies $`N^{-1/2}\sum g_i\sigma_i^a`$ have covariance $`q_{ab}`$. Draw a long zero-field list, generate that Gaussian vector and normalize the weights $`\exp(b Z_a)`$ within the list, leaving untilted draws uniform. The empirical ratios converge to the prescription by conditional laws of large numbers using a common Gaussian field. In the correction expand the cumulant in partitions. Each block uses an independent tilted pair conditional on the field. Expand its factors $`X_i`$ and average over $`i`$ **after** multiplying the blocks. This replaces each spin monomial by the multi-overlap $`N^{-1}\sum_i\sigma_i^{a_1}\cdots\sigma_i^{a_4}`$, canceling repeated indices in pairs. It retains changes within states.

For fixed $`b`$ the list limit may also follow the volume limit when the joint array converges. Indeed for $`D`$ samples, unnormalized single-weight averages have conditional mean at least one by flip symmetry and disorder-and-Gaussian averaged squared error at most $`e^{2b^2}/D`$. For products use independent lists by replica slot. The unnormalized test numerator has mean-square error $`O_r(e^{C_r b^2}/D)`$ since disjoint index tuples are independent conditional on the environment and overlapping tuples have bounded Gaussian second moments. On the event all weight estimates exceed half their conditional means, use boundedness of the normalized true ratio and a telescoping product of relative denominator errors, or the inverse factors bounded by two. On the complement use the bounded test and Chebyshev. This yields uniform approximation for fixed $`b`$. The leading error vanishes even for $`b=o(N^{1/4})`$. For a frozen-state input array with constant self-overlap, independent diagonal Gaussian noise averages to a common factor within each state and cancels, giving the usual Gaussian state-weight prescription. Reconstructing that array from a single overlap law requires additional structure.

## Fixed-field continuation and an error budget

For fixed intensive $`H`$, first form the following quenched responses, with $`M=\sum_i\sigma_i`$:

```math
p_m=G(M=m),\qquad K_{mn}=\mathcal L_{G\otimes G}(q_{12}\mid M_1=m,M_2=n).
```

These are constrained zero-field data. No positive-field pure states are needed. Put $`p_m(u)=p_m e^{um}/\sum_j p_j e^{uj}`$. For the two questions take respectively

```math
\sum_{m,n}p_m(u)p_n(u)K_{mn},\qquad
 \sum_{m,n}p_m p_n(u)\,|\cdot|_\# K_{mn},
```

then disorder-average. These are exact by disintegration. They include arbitrary redistribution inside each putative state. Conditioning on the total magnetization does not condition on a pure-state label.

A finite accuracy version need not store a histogram for every pair of magnetizations. Given the scalar weights, let $`\ell(u)=\log\sum p_m e^{um}`$. On $`[0,U]`$ divide into consecutive intervals $`[a,b']`$ with

```math
(b'-a)(\ell'(b')-\ell'(a))\le\eta^2
```

taking equality except possibly at the end. Continuity permits the greedy choice. Cauchy–Schwarz bounds the number by $`1+\sqrt{2NU}/\eta`$. For a left endpoint keep just two weighted histograms from the preceding sums. In either sum one may instead restrict each magnetization to sets carrying at least $`1-\delta`$ of its corresponding tilted mass and renormalize, and use conditional kernels within total variation $`\delta`$ there. The resulting error is at most $`3\delta`$ by coupling. For any intermediate parameter the symmetrized relative entropy between its one-replica measure and that at the left endpoint is at most $`\eta^2`$ by the exponential-family identity. Pinsker and the product bound add at most $`\sqrt2\eta`$ to either histogram in total variation. Negative fields follow by global spin reversal.

Thus at fixed $`H`$ take $`N\to\infty`$ with both tolerances tending to zero, or at fixed accuracy pass to any convergent subsequence then remove the error. This procedure targets the finite-field equilibrium distributions even if their zero-field limit differs from taking $`H\to0`$ first. It does not extrapolate a fixed-$`h`$ Gaussian error estimate to $`h=H\sqrt N`$.

## Context and sources

[Aguilar-Janita et al.](https://arxiv.org/abs/2610.20491) motivate the comparison with frozen-state RSB. I use gauge symmetry, a Lindeberg replacement of the normalized observable, and exponential-family response. The extra inputs are joint replica data or constrained responses. I do not infer them from the pair histogram.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6404) · [arXiv 2610.20491](https://arxiv.org/abs/2610.20491)

## Explicit proof of the mixed-point replacement

Fix the disorder for the derivative estimates. Every Gibbs tilt is a probability law, $|F|\le1$ and $|X_i|\le2$. In the joint cumulant with $k$ coordinate entries a term with $j$ blocks has weight $(j-1)!$ and modulus before that weight at most $2^k$. There are at most $(k+1)!\binom{k}{j-1}$ ordered partitions into $j$ nonempty blocks, by cutting a permutation. This also bounds the number of unordered partitions multiplied by $(j-1)!$. Summing gives the uniform derivative bound $4^k(k+1)!\le 100^k(k!)^2=C_k$ for every list of indices. Repeated indices are labeled slots. This argument applies directly to complex tests.

Use the hybrid vector $Z^{(i)}$ with Gaussian coordinates before $i$, zero at $i$, and signs thereafter, all nonzero entries scaled by $u$. In the telescoping sum for sign expectation minus Gaussian expectation, each summand compares adding the sign to adding the normal at the missing coordinate. Independence allows Taylor expansion conditional on the hybrid vector. Terms through degree three cancel. Taylor to degree three bounds the absolute difference by $(1+3)C_4|u|^4/24$ per site. At degree five the only surviving term is the fourth. The fourth moments differ by $1-3=-2$, giving coefficient $-1/12$. Sixth moments give a remainder at most $16C_6|u|^6/720$ per site.

Put $B_i=\partial_i^4 A$. Filling the missing coordinate of $Z^{(i)}$ with a Gaussian changes its expected $B_i$ by at most $C_6|u|^2/2$, by centering and the second derivative remainder. Each remaining sign replacement now uses the degree-three comparison on $B_i$ itself, at cost at most $C_8|u|^4/6$. Thus

$$\left|E B_i(Z^{(i)})-E B_i(ug)\right|\le C_6|u|^2/2+(N-i)C_8|u|^4/6.$$

After multiplication by $|u|^4/12$ and summation, the total remainder is bounded by $(16/720+1/24)C_6N|u|^6+C_8 N(N-1)|u|^8/144$. This proves the advertised constants. Averaging over disorder preserves the inequalities.

## Information cost

The Gaussian target is itself equilibrium in a random field. The single-weight mean-square estimate requires $D\gg e^{2b^2}$ for that guarantee to be useful at growing $b$, and products may demand more. At fixed nonzero intensive field, the magnetization-sector formula tilts the entire zero-field measure by $e^{\beta HM}$. Its kernels near extensive field-selected magnetizations can encode the very internal changes one seeks, even when their zero-field probabilities are exponentially small. The interpolation guarantee is conditional on access to these kernels. It supplies no predictive fixed-field closure from the ordinary overlap array.
