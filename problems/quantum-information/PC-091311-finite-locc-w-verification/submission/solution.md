# The separable verification gap for every W state is attained by finite LOCC

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Result and proof outline

For the one-copy, perfect-completeness problem [PC-91311](https://github.com/OpenRSI-Foundation/physics-commons/issues/12087), put
$$
 \kappa=\sqrt{\binom n2},\quad s_n=n/\kappa,\quad \beta=1/(1+s_n).
$$

**Theorem.** For every integer $n\ge3$ a finite-round LOCC test has gap $1-\beta$. This is optimal even among fully separable pass operators.

The new result here is the construction for **every $n\ge43$**. For $3\le n\le12$ I use Yu's Theorem A [#13275](https://github.com/OpenRSI-Foundation/physics-commons/issues/13275) and for $13\le n\le42$ Damböck's finite theorem [#14902](https://github.com/OpenRSI-Foundation/physics-commons/issues/14902). These are cited finite computer-assisted results. The present checker does not rerun those two proofs. Damböck also covered $n\ge10^{14}$ and Kuang [#15935](https://github.com/OpenRSI-Foundation/physics-commons/issues/15935) lowered this to $5\cdot10^9$. Their asymptotic estimates are not needed here.

I use Yu's balanced product effects and sector method, and Damböck's adaptive final site and two-site mass preparation. The new step is to **randomize the number of active sites**. A local filter raises identical small masses to a fixed mass or deletes them. We retain the whole count distribution up to a fixed cutoff. Each retained count uses two finite policies. Rounding a target upwards after failure, together with a compensating burn, makes their recursions finite and supplies opposite signs of the fourth moment. A single exact mixture after averaging over counts suffices. The remaining dependence on $n$ admits interval verification in $1/n$, including the limit endpoint. There is no error term to absorb at large $n$.

## 2. Local primitives and the equality conditions

Normalize local factors as $(1,\sqrt\kappa\, y_i)$. Write $S=\sum y_i$, $p_j=\sum y_i^j$, and $e_j$ for the elementary symmetric polynomials. Even for complex $y_i$,
$$
 |S|^2-\sum_i |y_i|^2\le 2|e_2|\le 1+|e_2|^2 .
$$
The first inequality uses $S^2=2e_2+\sum y_i^2$. Multiply by $\kappa/(n-1)$. The left side becomes the squared overlap with $W_n$ minus the mean squared overlap on the other $n-1$ weight-one dimensions. On the right the two terms in parentheses are vacuum and normalized symmetric weight-two overlaps squared. This extends by homogeneity and continuity to all product vectors. Summing over a separable decomposition of a pass effect with perfect completeness gives $1-\lambda_2\le 2\kappa\lambda_2/(n-1)=s_n\lambda_2$.

Our trees use real coordinates before twirling. A fresh site of mass $d$ has local effect $\operatorname{diag}(1,\kappa d)$, initially $d=1/\kappa$. Factors common to a branch are carried as scalar weights. Every split below is an equality of effects. Indeed for cumulative effect $E>0$ a split into $E_i$ is implemented by Kraus operators $\sqrt{E_i}E^{-1/2}$ after $\sqrt E$. A rank-one site is finished. Zero mass finishes at $y=0$.

* A diagonal gamble replaces $d$ by nonnegative masses with mean $d$. A finishing measurement chooses real $y$ with mean zero and second moment $d$ and takes the associated rank-one factor. These probabilities are weights on the vacuum input.
* At $S=0$, a burn of $h\le d$ reduces $d$ by $h$ on the vacuum branch and has the additional effect $\kappa h |1\rangle\langle1|$. In that outcome measure all other fresh sites in Z and pass exactly when they all give zero. This is a forced-one pass. Stopping at $S=0$ means burning all remaining masses, then rejecting the ordinary branch. Thus the Z test at the root passes precisely weight one.
* Ordinary passes will have $e_2=1$ and ordinary rejects $S=0$. Rejects with forced excitations have at least two. Thus every reject annihilates the target. Each pass saturates both upper-bound inequalities, including the one-forced-site limit because the other coordinates sum to zero.

Twirling means a uniform random permutation and a common local phase $\operatorname{diag}(1,\zeta)$ over the $(n+1)$st roots of unity. This is finite shared randomness. It separates excitation weights and makes all entries at a fixed weight depend only on the size of the intersection of the two subsets.

Write $A$ for vacuum pass. The symmetric weight-two value equals $A$ since $e_2=1$ on ordinary passes and forced passes have zero symmetric overlap there. The weight-one eigenvalues are $1$ and $1-s_n A$ by saturation. Define $Q$ as the vacuum-weighted sum of $e_4$ over ordinary passes. **If $Q=0$, the entire weight-two block is $A I$.** Here is a short verification. The analogous sum for ordinary rejects is $-Q$ by the vacuum to four-site matrix elements of completeness before phase averaging. For any ordinary reject, the sum of its weight-two entries over ordered disjoint pairs, omitting the common factor $\kappa^2$, is $6e_4$. Over pairs with intersection one the sum is $2p_4-p_2^2=-8e_4$, using $S=0$ and Newton's identities. Forced rejects have no off-diagonal entries at this weight. Both off-diagonal sums therefore vanish on the reject side, hence on the pass side, and permutation averaging proves the claim.

It suffices to obtain
$$
 Q=0,\qquad A>\beta,\qquad \lambda_{kj}<A\quad(k\ge3)
 \tag{1}
$$
for all sector eigenvalues. Mix this tree with probability $\beta/A$ and the root Z test otherwise. The resulting orthogonal maximum is exactly $\beta$.

## 3. The finite recursion

At a zero-sum node the remaining target is $K=1-e_2=1+p_2/2$ in the original units. After a rescaling, use local units with squares and masses scaled together, so the remaining target also scales like a mass. All formulas in a recursive call are in that call's units. Fix integers $H,J$, put $a=1/H$ and use targets $K_i=1+i/J$ for $0\le i\le2J$.

### Running a block

Launch a site of mass $x>0$ by finishing it at either sign of $\sqrt x$ equiprobably. There are $m$ identical sites of mass $a$ and one reserve of mass $y=K_i-ma\ge0$. Start in the positive orientation and reverse the entire block for a negative launch. If the sum within the block is $s>0$, finish the next site of mass $c$ by
$$
 (y_{\rm new},\text{weight})=(c/s,s^2/(s^2+c))\quad\text{or}\quad(-s,c/(s^2+c)).
$$
The mean and second moment are $0,c$. A success adds $c$ to the block's $e_2$. Process the $m$ sites first, then the reserve. Success through the end passes. Failure on the final reserve rejects. An absent reserve needs no measurement.

Failure on site $j$ of the identical sites restores sum zero. The block then has $e_2=(j-1)a-s^2<0$. The new target is
$$
 k'=K_i+s^2-(j-1)a>K_i .
$$
There remain $r=m-j$ identical sites and the original reserve. Stop if $r=0$. Otherwise choose a grid point $K_h\ge k'$ with $h>i$, or stop if the index would exceed $2J$. The code takes an upward enclosure of $k'$ and increases the chosen index if needed. Set $\rho=k'/K_h$. **Burn fraction $1-\rho$ of each remaining mass.** On the surviving branch divide all current mass units by $\rho$, that is, express the reduced masses in units $\rho$ times the old ones. They are again $r$ copies of $a$ and reserve $y$, with target $K_h$. A subsequent successful block collection contributes exactly $\rho K_h=k'$ in the old units. Cross terms with completed zero-sum blocks vanish. Thus rounding changes the policy without perturbing perfect completeness or the balance condition.

### At rest

Let $R(m,i,y)$ denote a policy at sum zero with $m$ identical masses and reserve $0\le y\le K_i-(m-1)a$ when $m>0$. For $m=0$ stop. Otherwise gamble the reserve to $Y=K_i-(m-1)a$ or zero, with upper probability $y/Y$. On the upper outcome run a block with $x=a$, $m-1$ identical sites and reserve $Y$. On the lower outcome relabel one identical site as reserve and enter $R(m-1,i,a)$. The range condition holds on this call and on every failure call above since $K_h>K_i$ and $r<m$. For all calls $m\le H$ and $Y\ge a$. The reserve dependence of every averaged statistic is affine. The two endpoints are stored as **lo** and **hi**. This recursion terminates and uses only finitely many local steps for any input.

## 4. Filtering and preparing the launch

For the row of the table in Section 7, every site independently gambles from $1/\kappa$ to $a$ or zero with upper weight $p=H/\kappa<1$. On vacuum the count $M$ is binomial $(n,p)$. This distribution is used to add branch effects. It need not be the count law on other input states. For $M>2H+16$ stop. For every smaller count we use the following finite table. Only pre-launch operations are described in this paragraph. Their forced passes have weight one only.

A state consists of $m$ identical sites of mass $a$ and up to two extra sites with masses $ia,ja$, indices between $0$ and $2H$. An index zero is absent. Table entries are attainable continuations. A zero record means stop. A better score can replace a record at any time. Every reference uses the old continuation at the time it is copied. Thus the order of updates defines finite trees, even at a fixed $m$.

1. Start the $m=0$ table with zeros. At every subsequent $m$, inherit the previous table by burning one site. When a slot is empty we may instead use that site to produce index $j>0$ with probability $1/j$ and zero otherwise, and use the previous layer. The updates for empty slots use the old zero entry throughout that row, before mirroring.
2. For $m\le H$ and $j=H-m$, candidate $(i,j)$ runs a block with launch $ia$ and reserve $ja$ at $K_0=1$ when $i>0$. For $i=0$ use $R(m,0,ja)$. Interchange of the extra sites is free.
3. Two passes through the rows propagate burns to lower indices and mean-preserving splits between two indices of the second slot. A hull scan selects endpoints. Between endpoints $l,r$ the weights are $(r-j)/(r-l),(j-l)/(r-l)$. After each pass retain the better of both orientations symmetrically. The final record with empty slots is the policy at count $m$.

The score is the midpoint estimate of $A$ less $c/1000$ times that of the pure $U^3$ coefficient defined below. Nothing requires an optimal score. Every choice, including the result of a floating-point comparison or a tie, gives a feasible continuation. Only the resulting inequalities are used.

## 5. Statistics and the uniform high-weight bound

Sum over pass leaves with their vacuum weights, using a forced leaf's weight just before the forced outcome. The polynomial is
$$
 P(T,U)=\mathbb E_{\rm pass}\prod_i(1+T y_i+U y_i^2).
$$
A forced factor is replaced by $hU$ for burn mass $h$, and unfinished sites measured at zero give factors one. Write $P_{kr}=[T^{2r}U^{k-r}]P$, $0\le r\le k$. In particular $P_{00}=A$ and $P_{22}=Q$. We omit pure terms proportional to $U$ before entry into the Section 3 recursion. They contribute only to weight one, which was already determined by saturation. Within the recursion we keep them, since multiplying by a prefix can move them to higher weights.

Averaging the launch sign retains exactly the even powers of $T$ in a finished block. Failure restores zero sum, and subsequent decisions are independent of that sign. Thus multiply the even polynomials for different blocks. Rescaling the continuation by $\rho$ multiplies its $P_{kr}$ by $\rho^k$, with an additional pure $U$ term from the burns of total mass $(1-\rho)(y+ra)$ for $r$ remaining identical sites. Use this rule **before** multiplying by the failed block. Keeping weighted degree at most eight is exact for all $k\le4$ because every multiplication uses nonnegative exponents. The code uses **Block** for an unfinished block with both parities, **P** for averaged records, and **run** for the successive failure cases followed by the all-success case. Failure at the terminal reserve is an ordinary reject.

For $k=3,4$, the exact eigenvalues of the averaged operator at weight $k$ are
$$
 \lambda_{kj}=\frac{\kappa^k}{\binom nk}\sum_{r=0}^k
 \frac{\binom{2r}r P_{kr}}{\binom kr\binom{n-k}r}
 \sum_{b=0}^{\min(j,r)}(-1)^b\binom jb\binom{k-j}{r-b}\binom{n-k-j}{r-b},
 \qquad 0\le j\le k. \tag{2}
$$
Indeed the sum of the entries with subset distance $r=|I\setminus J|$ is $\kappa^k\binom{2r}r P_{kr}$ by splitting the $2r$ singleton factors. Divide by the number of ordered pairs to obtain one entry. Take $j$ disjoint antisymmetric one-excitation pairs tensored with a symmetric state of weight $k-j$ on the rest. Starting at one nonzero coordinate, a second coordinate at distance $r$ flips $b$ pairs and exchanges $r-b$ of the other occupied sites. This gives the inner sum.

For completeness, these vectors indeed sample all scalars. Let $L$ be the incidence map adding one occupied site with coefficient one. At weight $d$ the commutator $[L^*,L]=(n-2d)I$ follows by cancellation of exchanges. The vector of $j$ antisymmetric pairs with the other sites empty is killed by $L^*$. Applying $L^{k-j}$ gives the vector just used and the commutator gives the $LL^*$ eigenvalue $(k-j)(n-k-j+1)$. These $k+1$ values are distinct since $n\ge2k$. The permutation-invariant matrices have dimension $k+1$ by the subset-distance orbits, so polynomials in $LL^*$ span them.

**A single entry bound controls all $k\ge5$.** At entry into a block or the first rest policy the effect is diagonal. The pass effect below that node is bounded by this effect in positive semidefinite order. In addition to a mass $x\ge0$ (possibly absent), the other masses have sum one. If $x=0$ is absent there is room to pad it with a zero since $H+1<n$ here. Pre-entry forced passes are irrelevant. After permutations the entry bound at weight $k$ is
$$
 E_k=\frac{\kappa^k}{\binom nk}\mathbb E_{\rm entry} e_k(\text{masses}).
$$
The expectation uses the vacuum scalar factors of entry nodes, and a stopped pre-entry branch contributes zero. At fixed entry let $z$ be the other $n-1$ masses. For $0\le i<n-1$,
$$
 (i+1)e_{i+1}(z)\le\frac{n-1-i}{n-1}e_i(z).
$$
One proof is Maclaurin's inequalities for normalized elementary means. Directly, for $i>0$ the sum $(i+1)e_{i+1}$ equals $e_i$ minus $\sum_l z_l^2 e_{i-1}(z_{\ne l})$. The factors $z_l e_{i-1}(z_{\ne l})$ have the same ordering as $z_l$, as is seen by subtracting two terms. The sum subtracted is at least $i e_i/(n-1)$ by the ordered-sums inequality. The endpoint with $e_n(z)=0$ also holds. Applying this to $e_k(z)+x e_{k-1}(z)$ gives
$$
 E_{k+1}\le \frac{\kappa}{n-1}\frac{k+1}{k} E_k\le E_k
 \quad(5\le k<n,\ n\ge43).
$$
The checker stores $e_5$ at entry as component **W** and averages it separately. This proves uniform control all the way to weight $n$.

## 6. Exact interpolation and finite certification of an infinite range

At each fixed $n$ combine count records with their binomial weights. Let $P^-,P^+$ be the records obtained with grid parameters $J_-,J_+$. The signs in the certificate give $v=-Q^->0$ and $u=Q^+>0$. Choose the first protocol with exact probability $u/(u+v)$ and the second with $v/(u+v)$. This gives $Q=0$ algebraically. All other statistics, including the separate entry bound, mix linearly. Exact probabilities exist by the finite recursions. Interval endpoints are only used for proving inequalities.

Here are details of the uniform verification. Write $z=1/n$, $d=\sqrt{1-z}$ and $w=\sqrt2 H$. If $B_i$ is the binomial mass at $i$,
$$
 \frac{B_{i+1}}{B_i}
 =\frac{w(1-iz)}{(i+1)(d-wz)}
 =\frac{w}{i+1}\left(1+\frac{z(w-i+1/(1+d))}{d-wz}\right).
$$
The checker verifies $d-wz>0$, sets the term at $\lfloor 7H/5\rfloor$ to one and recurs in both directions. It uses the second expression on intervals to avoid cancellation. After $B_{2H+16}$ any remaining terms affect only the normalizer. The ratio is decreasing in the index and at the cutoff its upper bound is below one. The omitted sum is thus bounded by the last weight times $r/(1-r)$ for that ratio $r$. If $n$ is at most the cutoff we simply stop at $n$. The code uses unnormalized $u,v$ with the same normalization for both schemes, and divides the final inequalities by the enclosed total mass.

For an inverse-size interval the products
$$
 D(b,k)=\prod_{i=0}^{k-1}\frac{1-(b+i)z}{i+1}
$$
represent $z^k\binom{n-b}k$. Hence $\kappa^k/\binom nk=((1-z)/2)^{k/2}/D(0,k)$ and the ratio of the two size-dependent binomials in (2) is $z^b D(k+j,r-b)/D(k,r)$. These expressions are regular down to $z=0$. We use singletons for $43\le n\le500$ and **all** closed intervals $[i, i+1]/(500\cdot2048)$ for $0\le i<2048$. This covers every remaining integer.

## 7. Certificate

The policy and interval checker is [verify.cpp](../verify.cpp). Parameters are integers.

| Sizes | $H$ | $J_-$ | $J_+$ | $c$ |
|---|---:|---:|---:|---:|
| 43–61 | 30 | 400 | 39 | 520 |
| 62–85 | 43 | 400 | 67 | 517 |
| 86–124 | 60 | 450 | 90 | 512 |
| 125 and up | 88 | 500 | 143 | 510 |

The following are **weakened lower bounds** from the enclosures. Each sector column takes the worst $j$ at the indicated weight. The first two moments in the minimum are normalized.

| $H$ | $\min(u,v)$ | $A-\beta$ | $A-\max_j\lambda_{3j}$ | $A-\max_j\lambda_{4j}$ | $A-E_5$ |
|---|---:|---:|---:|---:|---:|
| 30 | .00055 | .0024 | .0129 | .0667 | .0641 |
| 43 | .00021 | .0035 | .0106 | .0633 | .0598 |
| 60 | .00033 | .0044 | .0073 | .0590 | .0546 |
| 88 | .00016 | .0021 | .0047 | .0557 | .0508 |

The checker uses IEEE binary64 with gradual underflow, round to nearest, correctly rounded square root, no contraction and no reassociation. Integers used as exact inputs are small. Each elementary arithmetic endpoint is widened to the next representable value outward, including at zero. Zero shortcuts are exact. Multiplication takes extrema of all four endpoint products. Division checks a strictly positive lower denominator. Square roots are on positive intervals. Intermediate finite values are required. The alternate build uses the standard library successor instead of bit manipulation. Integer grid selection checks the upper-target inequality directly before a restart. Heuristic comparisons only pick legal operations. See [reproduction instructions](../README.md) and [output](../check_output.txt).

This proves (1) and therefore gives the claimed exact gap by the last Z mixture. Each tree is finite even for a very large fixed $n$. The bounds concern the number of copies via the spectral gap. No efficiency of synthesizing the local measurements or exact coins is asserted.

## Sources and attribution

- [PC-91311, problem and upper bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/12087)
- [Yu, #13275](https://github.com/OpenRSI-Foundation/physics-commons/issues/13275), [Theorem A and balanced measurements](https://github.com/hmyuuu/OP/blob/0954b272282a5aa8e2ef44981d71edcdbc440c52/problems/pc-091311-w-state-locc-verification/proof.md)
- [Damböck, #14902](https://github.com/OpenRSI-Foundation/physics-commons/issues/14902), [finite-size theorem](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/finite.md), [sector criterion](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/sectors.md) and [adaptive reserve construction](https://github.com/JD-AI-Research-Labs/physics-commons-pc91311/blob/84138e105948a5ae7493ddd835ead4427fd7b359/large.md)
- [Kuang, #15935](https://github.com/OpenRSI-Foundation/physics-commons/issues/15935), [previous large-size threshold](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91311/README.md)
- [Li et al., verification of phased Dicke states](https://arxiv.org/abs/2004.06873) for background

The sector formulas and local primitives above are rederived to specify the normalization and make the new finite certificate auditable. The earlier inputs and their respective ranges are credited in Section 1.
