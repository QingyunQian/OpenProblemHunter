# Endpoint restrictions by counting repeated syndromes

For [PC-90527](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707) let $S$ be the binary symplectic stabilizer of rank $r=n-k$. Let $d_j(S)$ denote the smallest size of the union of Pauli supports in a $j$-dimensional subspace of $S$. The following bounds apply to any realization of the indicated parameters, including non-CSS codes.

| Parameters | $d_1$ | $d_2$ | $d_3$ | $d_4$ | $d_5$ | $d_6$ | $d_7$ | $d_8$ | $d_9$ | $d_{10}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $[[245,226,\ge5]]$ | 6 | 81 | 136 | 172 | 196 | 211 | 221 | 227 | 232 | 235 |
| $[[252,231,\ge6]]$ | 15 | 88 | 143 | 179 | 202 | 218 | 227 | 234 | 238 | 241 |

The entries are lower bounds. Thus in the subclass with a nonidentity stabilizer of weight at most 5 or 14 respectively, the logical dimension ceilings improve to 225 and 230. Neither endpoint is excluded in the unrestricted problem.

## 1. First eliminate low-weight degeneracy

Use $t=0,1$ respectively, so the distance promised is $5+t$. Write $B(l)=1+3l+9\binom l2$. Two errors of equal syndrome whose product has weight at most $4+t$ must differ by a stabilizer. All labels are taken modulo phase.

Let $H$ be the span of all stabilizers of weight at most $4+t$, of dimension $h$. Choose a basis of such low-weight elements. Its support has size $s\le(4+t)h$. Off this support allow any error of weight at most two, plus an arbitrary Pauli on one further reserved outside coordinate when $t=1$. There are at least $4^t B(n-t-(4+t)h)$ choices. They have distinct syndromes, since any collision would differ by a low-weight stabilizer supported outside the support of $H$. They all commute with $H$. Thus
$$4^t B(n-t-(4+t)h)\le2^{r-h}.$$
This uses the disjoint-support packing idea of [Nemec and Tansuwannont](https://arxiv.org/abs/2306.00048), with a free coordinate for the even distance. Direct integer substitution excludes $1\le h\le r$ except $n=245,h=1$. There it also excludes $s\le3$. For $s=4$, count instead **all** errors of weight at most two commuting with the single generator. Their count is
$$ B(241)+4(1+3\cdot241)+5\binom42=263930.$$
On two occupied support positions one may choose the two commuting letters or one of two anticommuting letters at each position. The only possible distinct equal-syndrome pairs split that generator into complementary halves, giving three collisions. Even after subtraction the count exceeds $2^{18}$. Thus $H=0$ in both problems.

## 2. Restricted syndrome multiplicities

Take any $j$-dimensional $U\subseteq S$ of support $s$, and set $m=n-t$. For $t=1$, reserve one site outside this support. If no such site exists, all the claimed bounds hold already. On the other $m$ sites form the $3m$ single-site nonidentity errors. Let $z_a$ count those with syndrome $a$ against a basis of $U$ alone.

The number of errors of weight at most two on these sites that commute with $U$ is exactly
$$1+\sum_{a\in\mathbb F_2^j}\binom{z_a}{2}.$$
Indeed the sum counts pairs of distinct letters with the same syndrome. Pairs on different sites correspond bijectively to commuting two-site errors. Pairs on one site correspond bijectively to commuting single-site errors, by taking their product. The added one accounts for identity.

By §1, after appending any of the $4^t$ choices on the reserved sites all full syndromes are distinct. In particular
$$4^t\left(1+\sum_a\binom{z_a}{2}\right)\le2^{r-j}. \tag{1}$$
An untouched coordinate contributes three zeros. For $j=1$ each touched site contributes one more zero. Thus $z_0\ge Z=3m-cs$ with $c=2$ for $j=1$ and 3 otherwise. Put $q=2^j-1$ and $cs=qa+b$, $0\le b<q$. For the entire tested range $Z>a$. By balancing the remaining bins, the left side of (1) is at least
$$4^t\left[1+\binom Z2+(q-b)\binom a2+b\binom{a+1}2\right].$$
Moving one unit from a larger bin to a smaller one cannot raise this cost, so the bound holds also if the actual zero count exceeds $Z$. Substitution excludes every smaller support in the table. This argument uses simultaneous restrictions on an entire subspace, in contrast to checking minimum weight alone.

## Verification

Run `python3 -IB collisions.py` for the integer comparison and `python3 -IB independent.py` for a separate greedy minimization plus the degeneracy calculation. The exploratory `verify.py` uses a different relaxation. For a single word of weight $w$, twice the commuting count minus $B(m)$ is $F(w)=B(m)-4(3m-2)w+16\binom w2$. Character orthogonality sums these quantities over $U$ and divides by $2^j$ to count errors commuting with the entire subspace. Total weight across $U$ is at most $cs2^{j-1}$, since each nonzero single-letter syndrome anticommutes with half of $U$. Discrete convexity balances these weights, up to the decreasing range checked by the script. This first relaxation gives weaker numbers at ranks 6 and 8 in the second row. The table uses (1).
