# An all-rank four-mode positivity certificate throughout 1/4 ≤ σ² ≤ 3

PC-91728 · [Can Gaussian crosstalk erase an entire multiphoton signal sector at finite noise strength?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For M=4 and 1/4 ≤ σ² ≤ 3 the multiplier is positive for every k≥1. Moreover the unnormalized numerators increase strictly from rank 48 on. This bridges down to 1/4 from the existing all-rank strong-noise range starting at 3. The verification uses only Python integers and a tail estimate.

Partial. In particular this does not close the interval (1/512,1/4) at four modes. Run certificate.py with assertions enabled. The finite check is part of the proof.

All infinitely many signal ranks simultaneously at four modes in the intermediate-noise regime. The certificate covers a closed real interval without sampling noise strengths.

## Prior submissions and advance

[DTitovAI #18609](https://github.com/OpenRSI-Foundation/physics-commons/issues/18609) treats fixed rank and sufficiently many modes. I use the character and shifted Vandermonde formula from the trureturing four-mode note, which gives σ² ≤ 1/512 and σ² ≥ 3. Here a signed first moment certifies rank monotonicity after a finite cutoff in the intermediate regime.

## Reduction to 50 inequalities per cell

Use the variance convention of the card and $x=\sigma^2$. As in the four-mode source below let $m\in\mathbb Z^4$ have sum zero, $q=|m|^2/2$ (an integer), $s=\|m\|_1/2$, and
$$
 F(z)=e^{-\Delta/2}\prod_{i<j}(z_i-z_j)^2,\qquad
 W_m=F(\sqrt{x}m)e^{-qx}.
$$
The exponential of the Laplacian terminates at order six. We retain the factor 288 in all computations. The character numerator multiplied by 288 is
$$
 N_k=\sum_{s\le k}\binom{k-s+2}{2}W_m .
$$
Its sign is that of the requested multiplier. To recall the normalization, expand the difference of squared complete homogeneous characters of degrees $k,k-1$. Exponent vectors differing by $m$ have common remainder of mass $k-s$, giving the displayed multiplicity by subtraction. The GUE eigenvalue density is the Gaussian times squared Vandermonde normalized by 288 relative to four standard normals. Gaussian shifting by $i\sqrt{x}m$ gives the displayed polynomial since its initial degree is 12. These are the source reductions, not new here.

Put $A=\sum W_m$ and $B=-\sum s W_m$. One has $A\ge0$ by periodizing the distribution of the three phase differences from coordinate four. Indeed $W_m/288$ are its Fourier coefficients, absolutely summable for $x>0$, so the sum is the value of a continuous nonnegative density relative to normalized Haar measure. Direct differencing yields
$$
 N_{k+1}-N_k=(k+2)A+B-\sum_{s>k+1}(k+2-s)W_m .
$$
For $q\le1200$, $s\le\sqrt{2q}<49$. Thus for $k\ge48$ the last term involves only the discarded tail and $|k+2-s|\le s$ there. In fact after combining with the tail of $B$, the tail coefficient is either $-s$ or $-(k+2)$, so one tail bound suffices. It is enough to verify positivity with margin of the **truncations** of $B$ and $N_0,\ldots,N_{48}$. This bypasses resolving a very small fully wrapped density numerically.

## Error budget in the unnormalized sums

All estimates below hold on $[1/4,3]$. The code checks the coefficient one-norm of $F$ is at most $2^{30}$. For $q>1200$ there are at most $64q^2$ choices by counting the first three coordinates. The multiplicity for the low ranks or the absolute tail coefficient above is at most $3q$. Thus the discarded absolute contribution is at most
$$
 192\cdot2^{30}6^6\sum_{q>1200}q^9 e^{-q/4}<10^{-80}.
$$
For example the ratio is below $4/5$ and $e^{-300}<10^{-130}$.

On each of the 56 cells put $x=(p-u)/b$, $0\le u\le1$, as in the final loop. Then $p\ge17$, $b\ge8$. In the retained terms the sum of absolute polynomial coefficient norms in $u$, including multiplicities but excluding exponentials, is below $10^{42}$. Indeed there are at most $99^3$ lattice points, multiplicities at most 1225, and the per-point bound is $2^{30}(2400\cdot 25/8)^6$ by substitution and $(p+1)/b\le25/8$.

Expand $e^{-pq/b}e^{qu/b}$ through **total** degree 100 including the polynomial. The first omitted exponential index is at least 95. With $z=pq/b$, $e^{-z}z^j/j!\le1$, so discarded terms cost at most $10^{42}\sum_{j\ge95}17^{-j}<10^{-73}$.

Use $R=2^{600}$. The degree-300 exponential at $-p/b$ has error below $1/R$ by the alternating remainder. Flooring after multiplication by $R$ therefore gives error at most $2/R$ in real units. Successive fixed-point products, each with a floor, give error at most $3q/R$ for the $q$th power by induction, since both factors are at most one. This includes any values rounded to zero. The resulting total error is at most
$$
 10^{42}(3600/R)e^{150}<2\cdot 10^{-70},
$$
using $q/b\le150$. All remaining operations used for the comparisons are exact.

## Replaying the certificate

Run `python3 certificate.py` with assertions on. The code expands the discriminant and applies the Laplacian recurrence with exact division. It enumerates ordered representatives and restores orbit sizes by factorials. The common polynomial denominator is $100!\, b^{106}R$. Each exponential column uses integer $100!\, b^{100}(q/b)^j/j!$. Three cumulative sums in $s$ give the binomial weights.

For each polynomial $P=\sum_i P_i u^i$ in integer numerator units, the program first tests a crude lower bound and otherwise checks every Bernstein coefficient
$$
 \binom{100}{j}^{-1}\sum_{i=0}^j \binom{100-i}{j-i}P_i .
$$
The degree-100 Bernstein basis is nonnegative and sums to one. The threshold is the common denominator divided by $10^{67}$ and rounded down, still above $0.99\cdot10^{-67}$ after rescaling. All cells pass. This exceeds the combined error, proving the strict claims including cell boundaries.

## Verification

The 56 closed cells run from 1/4 to 3. The program checks 4,370 distinct (q,s) rows including the origin. Its floating expression is confined to failure diagnostics. The output records the four completed groups.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 certificate.py`.

## Sources

[Official statement for PC-91728](https://openrsi.foundation/openrsi-physics/commons/p/PC-091728/)

- [Four-mode normalization and earlier exterior intervals](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html)
- [Baumann et al., multiphoton tomography](https://arxiv.org/abs/2612.03989)
