# PC-90528 · Four endpoint improvements for ternary overlapping tomography

For the notation of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721), with **natural** logarithms,

$$
\phi_3(40)\ge47,\qquad \phi_4(100)\ge165,
$$

$$
d(3,3)\le\frac{156}{\ln(4826809/79507)},\qquad
d(4,3)\le\frac{720}{\ln(8388608000000000/181102311290543)}.
$$

The finite upper schedules and equality of the asymptotic liminf and limsup are not settled here. Qingyun Qian proposed the question. [#4686](https://github.com/OpenRSI-Foundation/physics-commons/issues/4686) had already posted a four-body bound of 162 using a block projection estimate. We use a different local restriction and include that previous result in the comparison. The proposal gives 45 for the first lower endpoint and asymptotic upper bounds approximately 38.054 and 188.038. Our upper constants are approximately 37.9923 and 187.7167.

## 1. A permutation inequality on a strength-two slice

A ternary column partitions the rows into three nonempty classes. Take a uniform permutation of rows. Mark a column if **any** ordered pair of its classes is separated (all of the first before all of the second). Different columns cannot both be marked. For separations $`A<B`$ and $`C<D`$ the nonempty intersections $A\cap D$ and $B\cap C$ give opposite order requirements.

For positive sizes $`(a,b,c)`$ of sum $s$, the marking probability is

$$
f(a,b,c)=2\sum_{\rm cyclic}\left(\binom{a+b}a^{-1}-\binom sa^{-1}\right).
$$

Here the exponent $-1$ means reciprocal of the binomial coefficient. To verify the formula count ordered separations and subtract one for each class wholly first or wholly last against both others. With two separations either there is a common extreme or transitivity forces three. With three there are exactly two extremes. Thus each marked column is counted once. In a strength-two array the column costs sum to at most one.

This gives the following arithmetic facts, all checked in [verify.py](verify.py) by enumerating triples.
* 39 columns require at least 15 rows, and 98 columns require at least 17 rows. Check $`39\min f>1`$ at 14 and $`98\min f>1`$ at 16. Smaller examples could be padded by repetition.
* With 98 columns on 17 rows, all columns are $`(5,6,6)`$ up to order, except possibly one $`(5,5,7)`$. The three least costs for distinct sorted triples are $1039/102102,7/572,1141/72930$. One third-cost or two second-cost columns exceed the budget.
* For 39 columns on $s=15,16$ rows, the sum of squared size deviations from **five**, over all 117 classes, is at most $`U_{15}=4416/77`$ and $`U_{16}=11175/44`$, respectively. For $b=384,519$ respectively bound it by $`b+39\max_t(\sum_{i\in t}(i-5)^2-bf(t))`$ over triples at that size. This is a rational certificate.

## 2. A bound on the number of 17-classes

Consider a ternary strength-three array on 99 columns and $s\in\{53,54,55,56\}$ rows. Each class has at least 17 rows by conditioning and applying Section 1. Let $r$ count **all** classes of size 17. Form their $`s`$-by-$`r`$ incidence matrix $V$ and set $H=2V^TV-11J$, with $J$ all ones. Its diagonal is 23. Given any one of these classes, condition on it. The other 98 columns obey the 17-row classification, so the intersections with size-17 classes of other columns are five or six, with at most one seven. A class of the same column is disjoint, but there is at most one other size-17 class in that column. Thus each row of $H$ has squared norm at most

$$
529+(r-1)+120+8=656+r.
$$

The rank is at most $s$ since the constant vector lies in the row space of $V$ (each column sums to 17). By trace Cauchy–Schwarz, valid also for an indefinite matrix, $`(23r)^2\le sr(656+r)`$. Consequently

$$
r\le R_s=\lfloor656s/(529-s)\rfloor.
$$

At 53 rows every column would have a 17-class, whereas $`R_{53}=73`$. By padding, strength three on 99 columns therefore needs at least 54 rows.

## 3. A global trace test

For $k$ columns on $M$ rows concatenate the three indicator columns of each symbol partition, right-multiplying each triple by $P=I-J/3$. Denote the Gram matrix of these concatenated columns by $G$. Since $\operatorname{tr}G=2kM/3$ and rank is at most $M$,

$$
\|G\|_F^2/k\ge 4kM/9.
$$

For a fixed column with size triple $t$ the diagonal block has squared norm $`D(t)=\sum_i t_i^2/3+M^2/9`$. Its off-diagonal blocks are $PTP$ with $T$ the corresponding three-by-three intersection table. We bound the sum of block squares in each block row.

**Strength three on 40 columns.** Pad a putative example to 46 rows. Every size triple is $`(15,15,16)`$ up to order by the first slice bound. For each table the squared norm of $PTP$ equals that of $T-5J$ minus $5/9$. Indeed both margins after subtraction are permutations of $`(0,0,1)`$, so orthogonal projection removes $1/3+1/3-1/9$. Condition on each of the three classes and apply the 39-column bounds. The entire block row costs at most

$$
D(15,15,16)+2U_{15}+U_{16}-39(5/9)=205999/252,
$$

which falls short of $4\cdot40\cdot46/9$ by $9/28$.

**Strength four on 100 columns.** Pad to 164 rows. Each symbol class gives a 99-column strength-three slice, so sizes are $`(54,54,56)`$ or $`(54,55,55)`$. Use $`\|PTP\|_F^2\le\|TP\|_F^2`$. Each row of $T$ at size $s$ is a triple $x$ with entries at least 17, summing to $s$. Its contribution to the latter square is bounded by

$$
\sum_i x_i^2-s^2/3\le b_s+(2s-105)\#\{i:x_i=17\},
$$

where $`(b_{54},b_{55},b_{56})=(0,2/3,8/3)`$, by direct enumeration. Across 99 other columns the number of such 17 entries is at most $`R_s`$ by Section 2. Thus each slice costs at most $`99b_s+(2s-105)R_s`$, namely $222,446,803$ respectively. Adding $`D(t)`$ gives at most $65023/9$ or $63820/9$, both below $65600/9$ as required. This proves both finite claims.

## 4. Shift the whole block and remove its origin

Write $k=3,4$ for strength, $n$ for column count. Include the three constant rows once. For each shift $`b\in\mathbb F_3`$ generate a fresh block indexed by **nonzero** $`x\in\mathbb F_3^k`$. Independently for each column draw a uniform nonzero vector $v$ and enter $v\cdot x+b$. Redraw for every block, including different shifts. A round costs $`3(3^k-1)`$ rows. In contrast with the proposal's independent column shifts, the shared shift makes the omitted origin redundant.

For a fixed nonconstant pattern on $k$ columns, let $t$ count entries equal to the current shift. The shifted right hand side is nonzero, so a solution could never have used the origin. To count misses let $`H(k,m)`$ count unrestricted $`m`$-by-$`k`$ ternary matrices whose image contains a fixed nonzero target. Track rank by adding rows. At rank $r$ there are $3^r$ choices staying and $3^k-3^r$ increasing. For final rank $r$ the desired fraction is $`(3^r-1)/(3^m-1)`$ by symmetry. Inclusion-exclusion over forbidden zero rows (possible only at zero target entries) gives miss probability

$$
p_t=1-\frac{\sum_{j=0}^t(-1)^j\binom tj H(k,k-j)}{(3^k-1)^k}.
$$

The lists in increasing $t$ are

* $k=3$ gives $147/676,43/169,49/169$.
* $k=4$ gives $134713/512000,70321/256000,36623/128000,19033/64000$.

The three shifts have independent blocks. Maximizing the product of their miss probabilities over the possible multiplicities gives $`q_3=79507/4826809`$ at $`(1,1,1)`$ and $`q_4=181102311290543/8388608000000000`$ at $`(1,1,2)`$. After $a$ rounds, a missing-pattern event has probability at most $`q_k^a`$ and depends only on the selected columns. The dependency degree is $`O_k(n^{k-1})`$. The symmetric Lovász local lemma therefore suffices at $`a=(k-1)\ln n/\ln(1/q_k)+O_k(1)`$ with a large enough additive constant. Multiplying by the round cost proves the stated limsup bounds. Strict improvement is certified by $`q_k^{3^k}<p^{3(3^k-1)}`$ with the respective old single-block miss probabilities $p$.

## Reproduction and background

Run **python3 verify.py** without optimization. [Checks](checks.txt) use exact fractions and integer powers for all inequalities. There is also a second miss count by following the dimension of the current affine solution space, taking the zero right hand sides first. For a nonempty affine space of dimension $i$ a nonconstant form has $3^k-3^{k-i}$ choices and cuts the dimension by one. A zero equation before the first nonzero equation has $3^{k-i}-1$ admissible constant forms. Afterwards a prescribed nonzero constant is attained by $3^{k-i-1}$ forms. The first nonzero equation must be nonconstant. Logs are only for display.

For context see [Francetić and Stevens](https://arxiv.org/pdf/1503.08876v1), whose constants use base-two logarithms, [Kokkala et al.](https://arxiv.org/abs/1901.03594) and [Sarkar and Colbourn](https://arxiv.org/abs/1603.07809).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
