# PC-90115 · One fewer multiplication for the alternating six-gluon amplitude

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90115) · [Accepted question #1108](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108) · [Pinned benchmark](https://github.com/radiatus-generis/six-gluon-amplitude-slp/tree/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d)

## Result

The benchmark minimizes the pair (nontrivial multiplications and divisions, total arithmetic operations) in lexicographic order. [submission.json](submission.json) improves the primary objective of Tier 1, leaving both Tier 2 outputs unchanged.

| Tier | Previous pair | New pair | New add/sub | Depth |
|---|---:|---:|---:|---:|
| Alternating {1,3,5} | (42, 53) | **(41, 65)** | 24 | 12 |
| Joint {1,2,3} and {1,2,4} | (48, 62) | (48, 62) | 14 | 11 |
| Disjoint sum | (90, 115) | **(89, 127)** | 38 | — |

This is an improved upper bound under the specified ordering. It trades one multiplication for thirteen additions/subtractions, increasing the total by twelve and the first-tier depth by one. No optimality or runtime claim is made.

## Why six products suffice for the three channels

Let $a_{ij}=\langle ij\rangle$, $b_{ij}=[ij]$ for $i<j$, $d_{ij}=a_{ij}b_{ij}=d_{ji}$ and $T_{ijk}=d_{ij}+d_{ik}+d_{jk}=-s_{ijk}$. Momentum conservation implies $R_i=\sum_{j\ne i}d_{ij}=0$ and $T_{ijk}=T_{\{i,j,k\}^c}$.

The reference formula already multiplies four bracket factors in each denominator. Group them in pairs as follows.

$$
C_1=(a_{12}b_{45})(a_{23}b_{56}),\quad
C_2=(a_{45}b_{12})(a_{34}b_{16}),\quad
C_3=(a_{56}b_{23})(a_{16}b_{34}).
$$

These supply both cross products in each of the next two identities. Thus $U$ and $V$ cost **one new multiplication each**.

$$
\begin{aligned}
U&=(a_{12}-a_{45})(b_{12}-b_{45})+a_{12}b_{45}+a_{45}b_{12}=d_{12}+d_{45},\\
V&=(a_{23}-a_{56})(b_{23}-b_{56})+a_{23}b_{56}+a_{56}b_{23}=d_{23}+d_{56}.
\end{aligned}
$$

Spend four more multiplications on $d_{13},d_{46},d_{14},d_{36}$. Write $Z=d_{13}+d_{46}$ and $W=U-V$. Then

$$
2T_{123}=U+V+Z,\qquad
2T_{345}=W-Z-2d_{36},\qquad
-2T_{561}=W+Z+2d_{14}.
$$

For the first identity, $U+V+Z=T_{123}+T_{456}$. For the others, $T_{126}+T_{456}=U-d_{36}+R_6$ and $T_{123}+T_{561}=V-d_{14}+R_1$. Substitution gives the displayed formulas. Doubling is an addition. The circuit compensates the common factor two only once, at the output.

## Assembly and signs

Use

$$
X=a_{12}b_{24}+a_{13}b_{34},\quad
Y=a_{13}b_{16}+a_{23}b_{26},\quad
K=a_{15}b_{12}+a_{56}b_{26}.
$$

These equal $\langle1|2+3|4]$, $-\langle3|1+2|6]$ and $-\langle5|6+1|2]$, respectively. Complementary sandwiches have opposite signs by momentum conservation. With $N_1=(a_{13}b_{46})^4$, $N_2=(a_{35}b_{26})^4$ and $N_3=(a_{15}b_{24})^4$, the [benchmark oracle](https://github.com/radiatus-generis/six-gluon-amplitude-slp/blob/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d/src/oracle.py) therefore takes the form

$$
A_{135}=
2\left[
\left(
\frac{N_1}{C_1 X (2T_{123})}
+\frac{N_2}{C_2 K (2T_{345})}
\right)\frac{1}{Y}
-\frac{N_3}{C_3 K X (-2T_{561})}
\right].
$$

All channel divisors are scalar multiples of the original ones on the kinematic variety. The implementation introduces no new exceptional divisor. It uses only the given bracket inputs, arithmetic and direct divisions, with no prime-dependent quantities.

The primary-operation count is 9 for the three $C_i$, 6 more for the three channels, 6 for the sandwiches, 9 for the fourth-power numerators, 4 to finish the denominators and 4 divisions, plus 3 multiplications attaching the channels. This sums to 41. The last seven multiplications can equivalently be counted as 2, 2 and 3 for the three denominator products after forming $C_i$.

## Reproduce

Run `python3 -IS verify_all.py` for an offline symbolic comparison and deterministic regeneration using the included [unaltered challenger](reference/challenger_submission.json). For the independent upstream tests use the [reference checkout](https://github.com/radiatus-generis/six-gluon-amplitude-slp/tree/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d) at the indicated commit. From this results directory, with the checkout in `$BENCH`, run

~~~sh
here="$PWD"
python3 -IS generate.py "$BENCH/challenger_submission.json" regenerated.json
cmp submission.json regenerated.json
python3 -IS audit.py "$BENCH/challenger_submission.json" submission.json
cd "$BENCH"
python3 -m src.check "$here/submission.json"
python3 -m src.check "$here/submission.json" --seed 10000 --points 256 --rational-points 32 --primes 2305843009213693951,2147483647,2147483629,1000000007,998244353
~~~

The [symbolic audit](audit.py) checks the actual DAGs. It expands their channel nodes in the polynomial ring of primitive brackets, checks the precise row-relation corrections, replaces the corresponding channels by common indeterminates with the proved scale factors, then cross-multiplies the two outputs exactly. It checks literal equality of the Tier 2 DAGs. The fixed node numbers refer to the pinned challenger and supplied result. Finite-field samples are additional tests. See [output](verification_output.txt), [work log](log.md) and [selected development records](trace/events.md).

## Attribution

Demetrio Belenky (radiatus-generis) supplied the problem, checker, reference formulas and challenger. This submission changes the alternating circuit and uses the original joint circuit unchanged from [challenger_submission.json](https://github.com/radiatus-generis/six-gluon-amplitude-slp/blob/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d/challenger_submission.json). Code and circuit files use the included [Apache-2.0 license](LICENSE). Original explanatory text uses CC BY 4.0. The work log identifies AI assistance.
