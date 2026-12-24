# Parent densities for the separated cage tower

Indices start at zero. Let $`P_+,P_0`$ project onto a plus spin and an actual spin zero, respectively. Write $`H_N(h)=\sum_x h_x`$ with $`h`$ a Hermitian $`R`$-site density, padding shorter terms by identities. The separation $`r\ge2`$ is fixed, as in the question. All statements about sufficiently long rings concern even $`N`$.

## The classification

Use real coefficients and the following linear space $`\mathcal A_{R,r}`$ of Hermitian densities. Split a trial density $`g`$ into matrix units grouped as $`g_\delta`$ by the change in **number of plus spins**. Define

```math
B_j=|-\rangle-(-1)^j|+\rangle,\qquad
 D_j=|-\rangle+(-1)^j|+\rangle .
```

Form a product word $`w_i`$ with zero spins at $`i,i+r`$, $`D`$ on the $`r-1`$ intervening sites and $`B`$ everywhere else. Use the site-specific vectors above. Set $`W_N=\sum_i(-1)^i w_i`$. The entire test defining $`\mathcal A_{R,r}`$ is

```math
H_N(g_\delta)W_N=0\quad(-R\le\delta\le R),\qquad
 N=2(r+R)+2,\,2(r+R)+4,\ldots,2(r+R)+10 .
```

These are five lengths. There is no unknown energy and no large-length limit in this prescription.

**Answer.** The required densities are exactly

```math
h=g+aI+\tfrac b2 P_0+cP_+,\qquad g\in\mathcal A_{R,r}.
```

Here one-site terms act on the first site of the density. The energy is $`aN+b+cn`$. Mod out by $`I`$ and by all $`I\otimes L-L\otimes I`$ with $`L`$ Hermitian on $`R-1`$ sites. In particular no symmetry restriction such as conservation of magnetization is imposed on $`g`$.

The equations have a sparse construction polynomial in $`r+R`$ at fixed $`R`$. For $`r\ge2R`$ one need only compute at $`2R`$ or $`2R+1`$ according to parity. Below I prove this reduction and also give explicit range-two generators and exact range-three dimensions.

## 1. Why the spectrum has to be affine

For the start at $`i`$, the sign for adding a plus at an occupied site $`j`$ in absolute coordinates is $`(-1)^j`$ on the short open arc and $`-(-1)^j`$ outside it. This follows by deleting the second zero from the cyclic enumeration and using even $`N`$. There is an overall $`(-1)^i`$. Hence $`W_N=\sum_n|r,n\rangle`$. Different starts have different zero pairs because $`2r<N`$.

Suppose all tower states are eigenvectors. Their component equation projected back to the same plus count involves only $`h_0`$ (the zero-change part of $`h`$). Fix an output configuration with zeros at $`0,r`$ and arbitrary plus bits on all remaining sites. Divide its equation by its nonzero signed amplitude. The result is a function $`F`$ of these bits equal to $`E_N(n)`$, depending only on their sum.

Here is the locality of this function. A term supported on an interval $`J`$ sums over input configurations identical to the output off $`J`$. For the same zero locations, the sign ratio uses only $`J`$. For different zero locations, $`J`$ must contain a changed output zero and hence meets $`\{0,r\}`$. A changed input zero also lies in $`J`$, and its mate is at distance $`r`$. Both short arcs and the interval then lie in a fixed neighborhood of the original pair, for instance $`[-2r-2R,3r+2R]`$ read modulo $`N`$. The two sign patterns agree everywhere else up to the overall start sign, independent of the far spins. Plus count conservation needs only a local comparison on $`J`$. Thus all exceptional terms are functions on a bounded neighborhood. Elsewhere each term is a function of its own $`R`$ bits.

Choose two free sites far from this neighborhood and more than $`R`$ apart. Their mixed binary difference vanishes identically. Assigning the remaining $`N-4`$ bits arbitrarily gives

```math
E_N(k+2)-2E_N(k+1)+E_N(k)=0,\quad 0\le k\le N-4.
```

At $`n=0`$ every far interval contributes the same all-minus diagonal entry $`a`$. The remaining correction is a constant $`b`$ independent of large even $`N`$, since unwrapping the fixed neighborhood preserves all signs. The first difference is obtained by flipping a single far bit. Only the $`R`$ windows through it change. On that arc the relative signs of a plus moved within a window depend only on its displacement, so this difference is a constant $`c`$, again independent of length. This proves the energy claim. Subtract the three stated elementary densities, noting that there are exactly two zero spins.

## 2. A finite annihilation criterion

Annihilation of every tower member is equivalent to $`H_N(g_\delta)W_N=0`$ for each $`\delta`$. In one direction project each annihilation equation onto the outgoing plus count. In the other, the summands from different $`n`$ for fixed $`\delta`$ have distinct outgoing counts.

Fix $`\delta`$ and divide the squared norm of this equation's left side by $`2^{N-2}`$. This replaces the two product words in each matrix element by normalized ones. The result is a polynomial in even $`N`$ of degree at most four for $`N>2(r+R)`$. To see this, start with the normalized $`B`$ product. Obtain each normalized word by a translated product of local replacements on $`r+1`$ consecutive sites, with its coefficients depending only on start parity. In the norm expansion there are four marked intervals, of lengths $`r+1,R,R,r+1`$ from ket, two densities and bra. Outside their union the contraction is one.

Classify ordered placements by start parities and by the exact overlapping pairs, each such pair carrying its signed relative displacement. The scalar, including both start signs, is constant for such data because disjoint components factor. For each required overlap the displacement belongs to a finite list. Impose the absence of all other overlaps by inclusion-exclusion over those finite displacement events. In any resulting system of relative-displacement equations, a simple cycle with a nonzero winding would require a sum of absolute directed advances large enough to wrap around. More explicitly each directed step from interval $`i`$ to $`j`$ is between $`-(L_j-1)`$ and $`L_i-1`$ for lengths $`L_i,L_j`$. The cycle sum has absolute value at most $`\sum_i(L_i-1)<N`$. So consistency around cycles is ordinary integer consistency. With compatible parities each connected component has exactly $`N/2`$ choices of a root, independently. This proves polynomiality including disconnected placements. The same argument gives independence of the scalar from $`N`$ by unwrapping each connected component.

Vanishing for all sufficiently large even lengths is therefore equivalent to vanishing at the five stated lengths. Conversely the test implies annihilation at **all** even lengths above that threshold. This proves necessity and sufficiency.

## 3. Stabilization as the separation grows

Here is a stronger simplification used for the dimension results. Divide the preceding normalized squared norm also by $`N`$ and assume $`r\ge2R`$ and $`N>2(r+R)`$. The resulting function is quadratic or lower in $`N`$, and for fixed parity of $`r`$ its coefficients are independent of $`r`$.

Indeed at each site the normalized letters $`B,D,0`$ are orthogonal. For two starts at shorter cyclic distance $`d\le N/2`$, the mismatch count for $`d>0`$ is $`2\min(d+1,r+1)`$ (at $`d=r`$ the coincident zero matches, giving $`2r`$ instead). For $`d<r`$ the mismatches are two intervals of length $`d+1`$, beginning at corresponding endpoints. For $`d>r`$ the defect intervals are disjoint. Therefore only $`1\le d<R`$ can contribute off the diagonal, since two length-$`R`$ density windows must cover every mismatch. For these $`d`$ the two intervals are separated far enough that one density window must cover each. The possible offsets are fixed independently of the separation. The factors see only the local endpoint words, start parities and the parity of $`r`$. Averaging over starts thus leaves constants. Both orientations of the shift are included.

On the diagonal, in each normalized product state the expectation of $`H^\dagger H`$ for $`H=H_N(g_\delta)`$ is

```math
\left|\sum_x \langle (g_\delta)_x\rangle\right|^2+
 \sum_{x,y:\,J_x\cap J_y\ne\varnothing}
 \left(\langle(g_\delta)_x^\dagger(g_\delta)_y\rangle
 -\overline{\langle(g_\delta)_x\rangle}\langle(g_\delta)_y\rangle\right).
```

Each sum before squaring is a sum of translates of local functions of width at most $`2R-1`$. No window contains both zeros. Contributions touching a zero depend only on the corresponding local endpoint type and parity. For a window of width $`m`$ the two interiors have $`r-m`$ and $`N-r-m`$ placements. Pure $`B`$ and pure $`D`$ interiors have the same two-site period average, since shifting by one exchanges them. Increasing $`r`$ by two at fixed $`N`$ adds a complete period to one and removes one from the other. Increasing $`N`$ by two adds one period. Thus the two sums are affine in $`N`$ with coefficients independent of $`r`$ at each parity. The average over the two start parities proves the claim.

It follows that three sufficiently large even lengths suffice in this regime. The two representative separations give the full large-$`r`$ answer, since a polynomial vanishing eventually is identically zero.

## 4. Quotient and explicit results

Expand a density in product words from a Hermitian one-site basis containing identity. Remove leading and trailing identities from a nonconstant word. On long rings distinct trimmed words have disjoint translation orbits. Vanishing translate sums therefore require zero total coefficient among all paddings of each such word, with scalar coefficient zero. Differences of successive paddings are the displayed telescoping terms. Their space has dimension $`9^{R-1}-1`$ since only scalar $`L`$ has zero difference (successively compare the outer factors). The affine eigenvalues imply that the three elementary densities are independent modulo the annihilators, and the identity is removed in the requested quotient. Its dimension is consequently $`\dim_\mathbb R\mathcal A_{R,r}-(9^{R-1}-1)+2`$.

| Range | Separation | Real symmetric annihilators | Imaginary skew annihilators | Parent quotient |
|---:|---|---:|---:|---:|
| 2 | all | 9 | 4 | 7 |
| 3 | 2 | 129 | 112 | 163 |
| 3 | at least 3 | 147 | 128 | 197 |

For range two one basis in the quotient consists of $`P_0,P_+`$, the four real Hermitian directions supported on the two-dimensional span of $`|00\rangle`$ and $`|+-\rangle+|-+\rangle`$, and the hopping term

```math
\sum_{s=\pm} (|s0\rangle\langle0s|+|0s\rangle\langle s0|).
```

Here $`0`$ in a ket means physical spin zero. The four directions annihilate locally because adjacent zero spins are absent and the signed amplitudes on two neighboring occupied sites are antisymmetric in the mixed sector. Hopping annihilation is checked by the same exact equations in the script. The four directions and the hop are independent modulo telescoping terms. The off-diagonal matrix entries changing both sites first detect the three directions involving the mixed vector and the hop, then the $`00`$ projector has nonzero sum on the all-zero ring. The two one-site energies are independent of these annihilators modulo scalar translations by varying $`n,N`$.

## 5. Exact reproducibility of the table

The program uses the unnormalized $`B_j,D_j,0`$ basis, expands only the local window and stores the other sites as ternary digits. The inverse change on a window is multiplied by $`2^R`$, so all rows are integral. It groups by output word and $`\delta`$, and separately solves the equations on real symmetric and imaginary skew parts. Integer elimination cancels a leading coefficient at each step and divides out gcds. Free coordinates are set to successive unit vectors, solved back over the rationals, and every basis vector is substituted into the equations. Call `ker, _ = classify(r,R)` and `quotient_basis(ker,R)` for explicit generators. A pair $`(k,V)`$ records the upper triangle of $`i^k V`$, completing $`V`$ symmetrically for $`k=0`$ and skew-symmetrically for $`k=1`$. Physical digits 0, 1, 2 in this interface mean minus, plus, spin zero. The program verifies equality of kernels within each stated row of the table. All interpolation steps and the extension from the tested separations were proved above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
