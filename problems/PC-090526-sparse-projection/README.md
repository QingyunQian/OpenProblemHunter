# PC-90526 · Sparse duals after pivot projection

For the binary CSS efficiency in [#3719](https://github.com/OpenRSI-Foundation/physics-commons/issues/3719), the following universal converses hold.

| Cap | Previous upper bound in proposal | New upper bound | Reduction |
|---:|---:|---:|---:|
| 144 | 1539/8 | **845/6** | 26.79% |
| 288 | 31213/48 | **4232/9** | 27.69% |
| 512 | 120185/64 | **21853/16** | 27.27% |

These are upper bounds for all lengths through the indicated caps. No construction or exact optimum is claimed. Degenerate codes are included. In fact only row weight at most six on both sides is used. The proposal is by Qingyun Qian. We use its classical projection and sphere comparison, then choose the pivots to expose more low-weight dual words and price them in a binary Fourier bound.

## 1. Controlling the projected parity matrix

We only need $d\ge3$, since $kd^2/n\le4$ otherwise. If a coordinate is missing on the X side, its single-site Z commutes with the stabilizer, hence is itself a stabilizer. Delete this fixed tensor factor, puncturing the checks. Do the same with X and Z interchanged and repeat until every column on either side is nonzero. This keeps $k,d$ and the weight bound, and can only increase efficiency. Hereafter $n$ denotes the remaining length. Exchange types to write $`r=\mathrm{rank}(H_X)\ge q=\mathrm{rank}(H_Z)`$, $m=n-r=k+q$, so $n\ge 2m-k$.

For **any** column basis $P$ of $`H_X`$, the kernel of the Z checks restricted to the complementary $m$ sites is a classical linear code of dimension $k$ and minimum distance at least $d$. Indeed restriction is injective on the Z span by orthogonality and independence on $P$. A nonzero word in the restricted kernel, extended by zeros on $P$, cannot belong to the X span, since the pivot values determine an X row combination. This is the projection in the proposal, related to [Sarvepalli and Klappenecker](https://arxiv.org/abs/0812.2674).

**Sparse projection lemma.** We can choose the pivots and a basis of the resulting classical dual so each basis word has weight at most six and the sum of their weights is at most

$$
T=\min\{5q,\lfloor(25q+2m)/7\rfloor\}.
$$

Group equal columns of $`H_X`$ and let $b$ count the nonrepresentatives. Within each class the $s-1$ consecutive weight-two pairs on a path through its $s$ sites are Z stabilizers by $d\ge3$. These give $b$ independent words. Reduce each original Z row modulo these pairs by moving each class's parity onto its representative. This does not increase weight. Extend the pairs to a basis using these reduced rows. If $`a_i`$ counts incidences of column $i$ in this basis, then $`a_i\ge1`$ and $`A=\sum_i a_i\le6q-4b`$. Each nonrepresentative has $`a_i\le2`$.

Choose the X column basis greedily in descending $`a_i`$. For $`F_j=\{i:a_i\ge j\}`$ the number selected there equals its X column rank $`r_j`$. For $j\ge2$, with $`b_j`$ nonrepresentatives in $`F_j`$, we have

$$
7r_j\ge2(|F_j|-b_j).
$$

In fact take $`r_j`$ original X rows spanning the restriction. On the representative columns this preserves distinctness and nonzeroness. At most $`r_j`$ such columns have weight one, and the total number of ones is at most $`6r_j`$. Summing over thresholds, the erased weight is at least $`r+(2/7)(A-n-b)`$ since $`\sum_{j\ge2}b_j\le b`$. Thus the surviving weight is at most

$$
\frac{5A-7r+2n+2b}{7}\le\frac{30q-5r+2m-18b}{7}\le\frac{25q+2m}{7}.
$$

The simpler $A-r\le5q$ gives the other term. This proof allows repeated columns and arbitrary row dependencies in the supplied checks.

## 2. Explicit sign polynomial in Fourier form

If $d$ is odd extend the classical code by an overall parity bit, otherwise leave it alone. Write $`M=m+(d\bmod2)`$ and $`D=d+(d\bmod2)`$. The dimension stays $k$ and distance is at least $D$. In the extended case the $q$ old dual generators extended by zero remain independent dual words. No sparsity is assumed for the parity constraint.

Use binary characters $`\chi_u(x)=(-1)^{u\cdot x}`$. We give the sign polynomial explicitly so the certificate needs no floating-point linear-program solver. Set $y=M-2D$. Starting at $`K_0=1,K_{-1}=0`$, take the positive initial stretch $0,\ldots,e$ of

$$
(i+1)K_{i+1}=yK_i-(M-i+1)K_{i-1}.
$$

These are coefficients of $`(1+z)^{M-D}(1-z)^D`$ by differentiation, so the stretch stops before degree $M$ or at the first nonpositive coefficient of degree $M$ (the sum is zero). Let $L$ be a common multiple of the binomial coefficients through $e$, $`h_i=LK_i/\binom Mi`$ on this stretch and zero elsewhere. Define

$$
H(x)=\sum_u h_{|u|}\chi_u(x),\qquad F(x)=2(D-|x|)H(x)^2.
$$

It is nonpositive at every nonzero codeword. Multiplying $H$ by $`\sum_i\chi_{e_i}-y`$ gives Fourier coefficients $`g_i=i h_{i-1}+(M-i)h_{i+1}-yh_i`$ on shell $i$. By recurrence only $`g_e,g_{e+1}`$ may survive, and both are nonnegative by the stopping rule. Thus the coefficient of $F$ at a vector of weight $a$ is

$$
Y_a=\sum_{p=e}^{e+1}g_p\sum_{l=0}^{\min(p,a)}\binom al\binom{M-a}{p-l}h_{p+a-2l}\ \ge0,
$$

using zero outside binomial ranges. Summing characters over the classical code $C$ gives the exact necessary inequality

$$
2^k\sum_{u\in C^\perp}Y_{|u|}=\sum_{x\in C}F(x)\le F(0)=2D\left(L\sum_{i=0}^eK_i\right)^2.
$$

## 3. Lower-bounding the dual sum

Include $`Y_0`$. For each $`1\le j\le\min(q,10,\lfloor M/6\rfloor)`$, take all $B=\binom qj$ sums of $j$ projected basis words. Across all these groups every vector is different by independence. Each group has weights in $`[1,6j]`$. Their total weight is at most $\binom{q-1}{j-1}T$ by incidence counting. We tighten this with column parities. A column of degree $i$ contributes exactly

$$
v_i=\sum_{l\ {\rm odd}}\binom il\binom{q-i}{j-l}.
$$

For any $\beta\ge0$ the group total is at most $`\beta T+m\max_{0\le i\le q}(v_i-\beta i)`$. This uses the original $m$ coordinates, since the extension contributes zero. Take the smaller of these two bounds as $U$. For any $a\ge0$ the group's contribution is at least

$$
\max\left\{0,\ B\min_{1\le i\le6j}(Y_i+a i)-aU\right\}.
$$

The verifier chooses nonnegative integer slopes by differences near the respective mean bounds. It takes the extrema over the **entire** stated domains, so no convexity assumption is needed. For comparison, [Wang et al.](https://arxiv.org/abs/2601.15446) study check-weight-constrained codes. Here the sparse basis, column parity bounds and Fourier estimates apply after pivot projection.

## 4. Exhaustive certificate

For a proposed cap $N$ and upper bound $G$, it suffices to exclude triples with $2m-k\le N$ and $`kd^2/(2m-k)>G`$. The classical Singleton inequality $k\le m-d+1$ implies $d\le N-m+1$. Thus the verifier loops over $m\le N$, $`3\le d\le\min(m,N-m+1)`$ and

$$
\max(1,2m-N,1+\lfloor2mG/(d^2+G)\rfloor)\le k\le m-d+1.
$$

For speed use the proposal's necessary sphere inequality first. Some translate of the radius-$`w`$ ball of volume $V$ contains at least $2^{k-m}V$ codewords. For $w\le m/2$ summing pair distances on $s$ such words after translation gives $`s(s-1)d\le2s^2 w(m-w)/m`$ by concavity on column counts. Hence for positive $`\Delta=md-2w(m-w)`$ we have $2^k V\Delta\le2^m md$. Then try the Fourier inequality with $`Y_0`$ alone, skipping division if it vanishes. Finally apply Section 3 individually for **each** surviving $k$. The code never extrapolates a discrete exclusion to a neighboring rank.

Run **python3 check.py** and **python3 audit.py**. Both use standard Python with integer and rational arithmetic and assertions enabled. [certificate.txt](certificate.txt) counts the exclusions. [audit.txt](audit.txt) reports a second enumeration ordered by dimension and distance, direct transforms on all binary cubes through dimension thirteen, and direct odd-intersection checks. The percentages in the audit are for display only.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
