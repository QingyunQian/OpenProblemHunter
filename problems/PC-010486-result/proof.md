# Two-sided coherent-information bounds separating both signs for untruncated squeezed cats

Certifying regions of both signs at the specified variance for the actual infinite-dimensional input. The regions include a weak-displacement wedge and both squeezing signs at a common displacement. No claim of a complete phase diagram or negativity on the entire unsqueezed half-line.

At displacement 4.25 the coherent information in bits lies strictly between $`-1.2\cdot10^{-8}`$ and $`-9\cdot10^{-9}`$ at zero squeezing, exceeds $`0.00039`$ at $`\tanh r=-3/4`$ and exceeds $`0.0000015`$ at $`\tanh r=21/25`$. I certify neighborhoods and a separate negative region $`0<\alpha\le0.1,\ |\tanh r|\le\alpha^2/10`$. A dimension-two continuity estimate makes both cutoffs quantitative. The positive-squeezing contribution extends positivity to an **untruncated** input. Both squeezing signs were already certified at finite input cutoff in Table S1 of the source paper. The unsqueezed intervals proved here are only $`0<\alpha\le0.1`$ and $`|\alpha-4.25|\le10^{-12}`$. The remaining unsqueezed line, boundaries of the positive regions and the general sign mechanism remain open.

## Sign theorem

Write $`a=\alpha`$, $`t=\tanh r`$ and use bits throughout. At noise variance $`1/e`$ the following are strict enclosures. A radius means both $`|a-a_0|`$ and $`|r-r_0|`$ are at most that number, with $`r_0=\operatorname{arctanh}t_0`$.

| $`a_0`$ | $`t_0`$ | radius | lower | upper |
|---|---|---|---|---|
| 4.25 | 0 | $`10^{-12}`$ | $`-1.2\,10^{-8}`$ | $`-9\,10^{-9}`$ |
| 4.25 | $`-3/4`$ | $`10^{-8}`$ | $`0.00039`$ | $`0.00043`$ |
| 4.25 | $`21/25`$ | $`10^{-10}`$ | $`0.0000015`$ | $`0.0000018`$ |

Also $`I_c<-0.01`$ throughout $`0<a\le1/10`$, $`|t|\le a^2/10`$. The boxes in the table are conservative. They contain an unsqueezed interval and prove at least two sign transitions along the fixed displacement slice by continuity.

## Two-sided bound

For an equal superposition of the two words tagged by orthogonal qubit labels $`R`$, the quantity is $`-S(R|B)`$. Thus at trace distance $`z`$ the error in bits is bounded by

```math
w(z)=2z+(1+z)h_2(z/(1+z))
\le z(4+\log_2((1+z)/z)).
```

This is Lemma 2 of Winter, with the continuous value zero at zero. Only the reference dimension matters. All Gaussian primitives here have finite energy, as do the normalized projections and the noisy outputs.

The annihilation equation for the displaced squeezed vector gives the real unnormalized coefficients $`u_n=d_n/\sqrt{n!}`$ with

```math
d_0=1,\quad d_1=b=a(1+t),\qquad d_{n+1}=b d_n-nt d_{n-1}.
```

The squared norm is $`Z=e^{a^2(1+t)}/\sqrt{1-t^2}`$. Indeed its Bargmann function is $`\exp(bz-tz^2/2)`$ and the two real Gaussian integrals with measure $`e^{-|z|^2}d^2z/\pi`$ give this value. Put $`C_j=\sum_{n<N,\ n\bmod3=j}u_n^2`$ and normalize the two truncated words separately. The purification distance to the original is at most

```math
z_1=\sqrt{(Z-\sum_{j=0}^2 C_j)/\min(C_0,C_1)}.
```

Each word overlap is bounded below by $`\sqrt{1-z_1^2}`$ when $`z_1<1`$. The same holds for the tagged vector. The bound can always be capped at one.

Apply the channel, project the receiver onto levels below $`M`$, and call the subnormalized joint matrix $`J`$, with $`K=\operatorname{Tr}_R J`$ and $`p=\operatorname{Tr}J`$. By projecting a purification the additional distance to the normalized projected state is at most $`\sqrt{1-p}`$. In particular

```math
S(K/p)-S(J/p)-w(z)\ \le I_c\le\
S(K/p)-S(J/p)+w(z),\qquad
z=\min(1,z_1+\sqrt{1-p}).
```

This is a convergent two-sided bound as a function of the two parameters. At fixed parameters the truncated input tends to the exact one. Hence along any diverging pair of cutoffs $`p`$ tends to one by trace contraction and tightness of the exact output.

To pass from the table centers to boxes, the Hilbert norms of the two derivatives of the normalized primitive are $`e^r`$ for displacement and $`1/\sqrt2`$ for squeezing, by acting with the generators on the vacuum. Here $`e^r<3.5`$ throughout. The norm of each projected center is at least $`1/\sqrt{10}`$ as checked below. Projection is contractive and normalizing two nonzero vectors costs at most twice the original distance divided by the first norm. Thus another $`30`$ times the radius covers the tagged input in trace distance.

### A wedge reaching zero displacement

For $`|t|\le a^2/10`$ and $`0<a\le0.1`$, the recurrence gives $`|u_n|\le(1.2a)^n`$ inductively since $`1.01/1.2+0.1/1.2^2<1`$. The first omitted terms relative to the single-rail code start at 3 and 4. The two distances to levels zero and one are at most

```math
\frac{1}{\sqrt{1-(1.2a)^2}}\max\left((1.2a)^3,\frac{(1.2a)^4}{0.999a}\right)<0.0022.
```

The overlaps are positive, so this holds for the tagged purification too. The first run in the certificate treats the single-rail code exactly as input ($`N=2`$, zero input tail by definition), giving $`-0.04549<I_c<-0.04548`$. Now $`w(0.0022)<0.031`$, proving the wedge claim.

## Finite matrix formula

With $`\eta=(1+1/e)^{-1}`$ the additive channel is pure loss of transmissivity $`\eta`$ followed by quantum-limited amplification of gain $`1/\eta`$. The amplitude gains cancel and the added vacuum variances sum to $`(1-\eta)/\eta`$. This also follows from the characteristic-function composition in the cited supplement. Put

```math
P_{n,l}={n\choose l}(1-\eta)^l\eta^{n-l},\quad
L_{n,l}=\sqrt{P_{n,l}},\quad A_{n,l}=\sqrt{\eta P_{n,l}}.
```

Loss takes $`n`$ to $`n-l`$ with amplitude $`L_{n,l}`$ for record $`l`$. The amplifier takes $`n-l`$ to $`n`$ with amplitude $`A_{n,l}`$ for added count $`l`$. These are the binomial and negative-binomial isometries with vacuum ancillas.

Set $`c_n=u_n/\sqrt{2C_{n\bmod3}}`$ on the two included classes below $`N`$, zero otherwise. Group the joint matrix by the conserved difference $`g=`$ mode level minus qubit label modulo three on the two matrix indices. In each block use just the levels $`i`$ with $`(i-g)\bmod3`$ equal to 0 or 1. The post-loss matrix and the final projection are

```math
R^g_{ij}=\sum_{l\equiv-g\ (3)}c_{i+l}c_{j+l}L_{i+l,l}L_{j+l,l},
\qquad
J^g_{ij}=\sum_{l=0}^{\min(i,j)} A_{i,l}A_{j,l} R^{g-l}_{i-l,j-l}.
```

All indices outside the level support give zero. Tracing the qubit keeps entries in each block with $`i\equiv j\bmod 3`$ and adds them by residue. No intermediate amplifier tail is dropped when computing these entries.

## How the certificate controls rounding

The sole purpose of the companion program is to certify the four finite inequalities used above. The proof here gives error margins independently of any numerical linear algebra package.

1. Use units $`1/B`$ with $`B=10^{36}`$ and set $`S=B^2`$. The input recurrence and squared weights are rational. For $`Z`$ the exponential Taylor sum through 360 has remainder below $`10^{-80}`$ for arguments in $`[0,60]`$ by the first omitted term and a geometric tail. Dividing by a downward-rounded square root gives an upper bound. The program rounds both distance square roots upwards, with the output trace allowance below.
2. The alternating exponential sum through degree 65 approximates $`1/e`$ within $`1/66!`$. Rounding $`\eta`$ to the grid $`1/S`$ therefore costs less than $`2/S`$. Propagate binomial probabilities by the one-step Bernoulli recurrence. Each update is a convex combination with entries in $`[0,1]`$ and costs at most $`3/S`$ additional error. Through level 500 both squared amplitude tables have errors below $`1600/S`$, including the extra $`\eta`$ and rounding. Taking roots costs at most 41 units of $`1/B`$. Each $`c_n`$ costs at most one unit. All rounded amplitudes have magnitude at most one.
3. For the post-loss Gram matrix round each product $`cL`$ first, costing at most 43 units, then sum at most 500 products and round once. This gives fewer than 50000 units per entry. The exact Gram entries are at most one in magnitude. The amplifier sum therefore costs less than $`3\cdot10^7`$ units per entry including the two amplitudes. Thus the joint trace error is below $`10^{11}/B`$, including all blocks. Both $`J`$ and $`K`$ have entry errors below $`10^8/B`$.
4. In each real symmetric block of size at most 500 apply plane rotations to make the matrix tridiagonal. For integers $`x,y`$ to rotate, use $`r=\lfloor B\sqrt{x^2+y^2}\rfloor`$ and coefficients $`\lfloor xS/r\rfloor/B,\lfloor yS/r\rfloor/B`$ when $`y\ne0`$. These approximate the exact rotation on the current pair within three units each. For entries bounded by two, each left or right update has error below 40 units against the corresponding exact operation on that same input. Reflecting one triangle and imposing the exact annihilation gives entry errors below 200 units for one similarity. The operator norm cost is at most 500 times this per step. Exact rotations preserve the accumulated operator norm error even though the next rotation depends on the rounded data. With fewer than 125000 steps and initial exact norm at most one, the bound by two follows by induction. Total spectral error so far is below $`10^{12}/B`$.
5. At an integer shift the tridiagonal inertia recursion rounds each pivot upwards, replacing a zero result by one. This is exact elimination for a matrix with diagonal perturbations of at most two integer units, since the preceding rounded pivot is used in the next Schur update. Thus each count below the shift is valid up to a two-unit eigenvalue displacement. Even if nearby counts fluctuate, a split assigns a new upper or lower endpoint to an index only when that count justifies it. Starting from $`[0,2B]`$ for the original positive matrix, the bisections end at width at most $`10^{10}`$. Each reported lower endpoint differs from its exact eigenvalue by less than $`10^{-23}`$ in physical units.
6. Both total masses exceed $`1/2`$ with ample slack (the output distance check also implies this). With at most 1000 eigenvalues per list, normalizing costs less than $`10^{-18}`$ in total variation. The classical entropy continuity bound $`h_2(v)+v\log_2(1000)`$ at that variation gives less than $`10^{-15}`$ for the two errors combined. Logarithms alone use Decimal with 62 significant digits and correctly rounded natural log. All positive normalized entries exceed $`10^{-38}`$, log ratios are below 100, and fewer than 1000 nonnegative terms are summed in either entropy. Even an absolute error of $`10^{-45}`$ per term or addition suffices, well above the rounding scale here. The program includes a combined $`10^{-14}`$ bit allowance and tests the stated endpoints with slack.

## What competes physically

For the binary ensemble, pure conditional inputs have equal receiver and environment entropies individually. Subtracting their averages leaves precisely $`\chi_B-\chi_E`$. Thus each negative region certifies a strictly larger Holevo quantity for the environment, and each positive region a strictly larger one for the receiver. Squeezing changes the photon-number weights within each residue class, hence also the overlap of the loss and addition records in the two Gram sums. A bound on the survival of one pair of components does not compare these two distinguishabilities. At the same displacement, either sign of sufficiently chosen squeezing can reverse their order. This does not imply monotonicity in squeezing or identify Holevo information with single-shot accessible information.

## Context and sources

[Table S1 of arXiv:2612.04887](https://arxiv.org/pdf/2612.04887#page=10) already certifies positive coherent information at $`\alpha=17/4`$, both for $`r=-1`$ and $`r=6/5`$, for truncated inputs at $`\sigma^2=46/125>1/e`$. Adding independent displacement noise of variance $`46/125-1/e`$ realizes that channel from the channel here. Data processing thus gives positivity at $`1/e`$ for both of their truncated inputs. The code family and numerical sign plot also come from that paper. My contribution is a two-sided analytical enclosure with integer certificates, including a positive-squeezing region, a negative unsqueezed interval and the sign reversal at fixed displacement for the untruncated input. The entropy continuity inequality is Winter's.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10486) · [arXiv 2612.04887](https://arxiv.org/abs/2612.04887) · [arXiv 1507.07775](https://arxiv.org/abs/1507.07775)
