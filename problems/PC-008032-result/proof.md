# A uniform finite-depth comparison for QAOA on every signed predicate

Prove the sparse-to-dense fixed-angle limit for arbitrary fixed arity and predicate, including correlations within a clause.

For $`m=\alpha n`$ and $`\alpha\ge1`$ the first two disorder moments of the expected centered QAOA energy per spin differ from their Gaussian mixed-spin counterparts by $`O_{p,r,\gamma}(\alpha^{-1/2})`$ uniformly in $`n`$. Both limiting energies self-average. This allows the two limits to be exchanged for the mean.

## Setup

Write $`D_j`$ for the diagonal operator of clause $`j`$ minus its uniform mean, including the random indices and literal signs. They are iid, have norm at most one, and are mean zero even conditional on their index tuples. For strings $`x,y`$ and $`R=x\cdot y/n`$,

```math
E[D_j(x)D_j(y)]=\sum_{S\ne\varnothing}\widehat f(S)^2 R^{|S|}.
```

Independent literal signs kill distinct Fourier subsets even when indices coincide. Sampling the indices independently gives the indicated power exactly.

Let $`C=\alpha^{-1/2}\sum_{j=1}^m D_j`$, using the actual ratio $`\alpha=m/n`$. Let $`F(C)=\langle C\rangle_{\rm QAOA}/n`$ where all cost layers use this same $`C`$. This is exactly the requested rescaled excess fraction. For fixed $`n`$ as $`m\to\infty`$ the ordinary vector central limit theorem on the diagonal entries gives the Gaussian cost $`G`$ with the stated covariance. This also gives convergence of the first two moments of $`F`$ by continuity and uniform integrability, since $`|F|\le\max_x |C(x)|/n`$ and each centered bounded sum has uniformly bounded fourth moment at fixed $`n`$. The essential issue is uniformity in $`n`$.

## Keeping the whole clause as a label

Consider $`E F^h`$, $`h=1,2`$, using $`h`$ replicas of the scalar expectation. In each replica expand the final observable as one marked root clause with prefactor $`1/(n\sqrt\alpha)`$. Propagate backwards. Mixer conjugations preserve support and norm. For each cost layer expand the commuting adjoint actions as a product over labels $`j`$ of

```math
\sum_{a\ge0}\frac{(i\gamma_\ell/\sqrt\alpha)^a}{a!}\,{\rm ad}_{D_j}^a.
```

For each finite system the series is absolutely convergent. Signs of the angles do not matter for estimates. Each diagram records the roots and all nonnegative multiplicities per layer, replica and label. It is multilinear in the individual occurrences. A label appearing only once, counting marks too, vanishes after expectation.

Relabel the $`k`$ distinct used labels from 1 to $`k`$ in all possible ways and multiply the sum by $`(m)_k/k!`$ for the injections and relabeling, with falling factorial zero above $`m`$. Say there are $`s\le h`$ distinct root labels. For every other label record its first layer of use, ordering the layers backwards, replica by replica. It must intersect a tuple already available at the start of that layer. Indeed the commuting actions can put this label first, where a disjoint commutator vanishes. Available support in that replica is contained in the root and earlier tuples. We may overcount by making all roots and all earlier layers available. In particular labels newly used in one layer cannot sustain one another by same-layer intersections.

## Uniform summable bound

Fix the root assignments and counts $`k_j`$ of newly encountered labels in the $`2p`$ or fewer ordered layers. Expose the tuples in this order. A new independent tuple hits the available sites with conditional probability at most $`r^2(s+\sum_{i<j}k_i)/n`$. Multiply these bounds for all new labels. There is no restriction needed on extra intersections or on multiple occurrences. For fixed labels there are at most $`k^h`$ root assignments and $`(k-s)!/\prod k_j!`$ layer assignments once roots are fixed.

On removing all powers of $`\alpha`$, the sum of norm weights for multiplicities of one label is at most $`B=\exp(2h\sum_\ell|\gamma_\ell|)`$, since each commutator costs at most two. Write $`d`$ for total occurrences including roots. Combining the normalizations with the injections gives

```math
\frac{(m)_k}{m^k}\,\alpha^{k-d/2} n^{k-h}.
```

Here $`d\ge2k`$. The intersection probabilities leave $`n^{s-h}\le1`$. Consequently the absolute sum after discarding the first two factors of the display is bounded by a sum over $`s`$ and the layer counts of

```math
k^h B^k \prod_j \frac{[r^2(s+\sum_{i<j}k_i)]^{k_j}}{k_j!},\qquad k=s+\sum k_j.
```

This is finite even with any additional fixed polynomial in $`k`$. Absorb the polynomial into a larger exponential base, then sum the last count using $`\sum x^a/a!=e^x`$. This merely increases the exponential base for earlier counts. Repeat the finite number of times. This is where fixed depth and commutation within a layer enter.

## Comparison and limits

All terms with $`d>2k`$ cost at most a constant times $`\alpha^{-1/2}`$. In the others replacing $`(m)_k/m^k`$ by one costs $`O(1/m)`$ by the birthday union bound $`k(k-1)/(2m)`$ and the polynomially weighted estimate. What remains depends on $`n`$ but no longer on $`m`$. Sending $`m`$ to infinity at this fixed $`n`$ identifies it with $`E F(G)^h`$ by the first paragraph. This proves the uniform assertion without separating the Fourier monomials into fictitiously independent sparse interactions.

For completeness the sparse mean has a limit at every fixed density (including limits of integer ratios). A uniformly chosen root has a depth-$`p`$ neighborhood converging to a finite random factor tree with Poisson mean $`r\alpha`$ forward clauses per variable and $`r-1`$ new variables per forward clause. To see this, truncate exploration at a fixed number of exposed sites. Unexposed tuples are independent conditional on avoiding previously queried sites. Their counts at any fixed frontier have the binomial-to-Poisson limit with collisions of probability $`O(1/n)`$ for fixed truncation. Then remove the truncation since a finite-depth Poisson tree is finite almost surely. The root expectation uses only this neighborhood and is bounded by one before multiplying by $`\sqrt\alpha`$. Two uniformly sampled roots have independent limiting neighborhoods by the same exploration, so the sparse variance vanishes.

The Gaussian means are Cauchy by comparison to a fixed arbitrarily large density and then taking $`n`$ large. They are bounded by the same comparison at density one. The second-moment comparison and the sparse variance limit likewise give vanishing Gaussian variance. Sending the density to infinity now proves equality of the limiting performances. Adding an independent Gaussian constant of variance $`n\widehat f(\varnothing)^2`$ changes only a global phase and an energy per site vanishing in mean square.

## Context and sources

Chen, Huang and Marwaha (2310.01563) motivate the question. Basso et al. (2204.10306) treat the signed monomial case. The argument here keeps each clause intact, sums the expansion by first encounter in the backward circuit, and uses a Gaussian limit at fixed system size.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8032) · [arXiv 2310.01563](https://arxiv.org/abs/2310.01563) · [arXiv 2204.10306](https://arxiv.org/abs/2204.10306)
