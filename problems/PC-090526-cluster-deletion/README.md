# Deleting connected checks before bounding CSS efficiency

For [PC-90526](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90526), we obtain the following universal upper bounds. They apply to all binary CSS codes with check weights at most six, including degenerate codes, even without a qubit degree constraint.

| Length cap | Previous upper bound | New upper bound | Decrease |
|---:|---:|---:|---:|
| 144 | 845/6 | **968/9** | 23.63% |
| 288 | 4232/9 | **51984/143** | 22.69% |
| 512 | 21853/16 | **8381/8** | 23.30% |

The objective is $kd^2/n$. See [the proposal #3719](https://github.com/OpenRSI-Foundation/physics-commons/issues/3719) and [our earlier #4678](https://github.com/OpenRSI-Foundation/physics-commons/issues/4678) for the baselines. We use the binary Fourier test and parts of its verifier from [#4678's materials](https://github.com/QingyunQian/OpenProblemHunter/tree/6b751d7178621729182516a592f0cca2461a9f40/problems/PC-090526-sparse-projection). The new step is a shorter classical code obtained by forcing an entire connected cluster out of the pivot projection. Its dual still has a controlled sparse basis. We also reduce the verification to one dimension per length-distance pair. The three exact maxima are open.

## 1. The deletion theorem

We need only $d\ge7$, since $k\le n$. If a coordinate is absent from all Z checks, its single-site X is a stabilizer by distance. Split off the fixed qubit by multiplying the X checks as needed and deleting it. The same holds with the roles reversed. This leaves $k,d$ unchanged and cannot increase check weight or decrease efficiency. Repeat, and use $n$ for the remaining length. Take independent subsets of the checks as bases and exchange sides so the X and Z ranks satisfy $r\ge q$. Set

$$
t=\left\lfloor(d-2)/2\right\rfloor,\qquad m=n-r-t,\qquad b=q-t.
$$

**Theorem.** There exists a classical binary linear $[m,k,\ge d]$ code whose dual has a basis of $b=m-k$ words of weight at most six and total weight at most

$$
T=\min(6b,5b+3t+1).
$$

**Why a connected cluster is removable.** Join Z basis rows if their supports intersect. In any connected set of $l$ rows, order the rows by removing leaves from a spanning tree. Each except the last intersects a later row. Partition the union by the last row touching each site. The first $l-1$ batches have size at most five and the last has size at most six. For a Z word on the union, scan in that order, toggling the current row if it makes the current batch lighter. Subsequent toggles never touch settled batches. The final weight is at most

$$
2(l-1)+3=2l+1.
$$

For $l\le t$ this is strictly below $d$. Thus every Z word supported in the union and commuting with X is a Z stabilizer. This argument uses only changes of representative. In particular it is valid in the presence of low-weight stabilizers. More generally a check cap $2w$ gives $(w-1)l+1$.

A component of at least $t$ rows exists. Indeed the Z components partition all sites by coverage. Each X basis row restricted to one component still commutes with all Z checks, since each Z check is wholly in one component. This restriction has weight at most six and so belongs to the X span. Consequently any Z logical restricts to a commuting Z word on each component. If every component had at most $t$ rows, all the restrictions would be stabilizers by the preceding paragraph, contradicting $k\ge1$. Take a connected set of exactly $t$ rows, for example by growing from one row. Its union $U$ has size $s\le5t+1$.

**Projection.** Let $h$ denote the dimension of the Z stabilizers supported in $U$. We have $h\ge t$. The X columns indexed by $U$ have rank exactly $s-h$, since their kernel is precisely the just-characterized space of Z stabilizers. Choose an X column basis $P$ extending a basis of those columns. There are $r-s+h$ pivots outside $U$.

On the complement of $P$, the kernel of the restricted Z matrix has dimension $k$. Indeed the restricted rows stay independent since a Z stabilizer supported in $P$ vanishes by X column independence. A nonzero kernel word extended by zeros on $P$ is an X logical, since an X stabilizer zero on the pivots is zero everywhere. In particular the classical distance is at least $d$.

Every site of $U\setminus P$ is forced to zero in this classical code. To see this, its X column is a sum of pivot columns in $U$. The corresponding dependence vector has this one nonpivot entry and is a Z stabilizer by the cluster lemma. Its parity equation on the complement of the pivots forces the entry to vanish. Delete all $h$ such zero coordinates and append $h-t$ zero coordinates to reach precisely $m$. This proves the dimension and distance claims.

**Sparsity.** Restrict the original Z basis to the complement of $P\cup U$. The chosen $t$ rows vanish. The others have at most $6(q-t)-(r-s+h)$ incidences there, since every pivot outside $U$ is covered by at least one of those other rows. Take a basis from the restrictions and add unit checks for the padded positions. Its total weight is at most

$$
6(q-t)-(r-s+h)+(h-t)=6b-r+s-t\le 5b+3t+1.
$$

The last inequality uses $r\ge q=b+t$ and $s\le5t+1$. Each row has weight at most six, giving the other bound and completing the proof.

## 2. Exact exclusion test

For clarity we specify the full test used in [check.py](check.py). If $N$ is the cap and $G$ the claimed ceiling, then $n\ge2(m+t)-k$. A violation would require dimension at least

$$
k_0=\max\left(1,2(m+t)-N,1+\left\lfloor\frac{2(m+t)G}{d^2+G}\right\rfloor\right).
$$

We can pass to dimension exactly $k_0$ by adjoining independent coordinate constraints one at a time. A nonzero code has a nonzero coordinate functional. Each extra dual generator costs one unit, while the permitted total increases by at least five per generator. Thus test just $k=k_0$, $b=m-k$. Discard $k>m-d+1$ by puncturing $d-1$ coordinates.

For a radius $w\le m/2$ let $V=\sum_{j=0}^w\binom mj$. Some translated ball contains $a\ge2^{k-m}V$ codewords. Their ordered distance sum lies between $a(a-1)d$ and $2a^2w(m-w)/m$ by the column counts and concavity. Hence $2^k V(md-2w(m-w))\le2^m md$.

For remaining pairs set $M=m+(d\bmod2)$ and $D=d+(d\bmod2)$ by adding a parity bit if necessary. Old dual vectors extend by zero. Put $y=M-2D$, let $K_j$ be the coefficients of $(1+z)^{M-D}(1-z)^D$, and let $0,\ldots,e$ be their initial positive run. It ends before $M$ or at index $M-1$ at latest since their sum is zero. Clear denominators with $L=\operatorname{lcm}_{j\le e}\binom Mj$ and put $h_j=LK_j/\binom Mj$ on the run, zero elsewhere. With $\chi_u(x)=(-1)^{u\cdot x}$ use

$$
H(x)=\sum_u h_{|u|}\chi_u(x),\qquad F(x)=2(D-|x|)H(x)^2 .
$$

The coefficients of $2(D-|x|)H(x)$ on shell $j$ are $j h_{j-1}+(M-j)h_{j+1}-yh_j$. By $(j+1)K_{j+1}=yK_j-(M-j+1)K_{j-1}$ they vanish except at $e,e+1$, where they are nonnegative by truncation. Convolving with $h$ gives nonnegative Fourier coefficients $Y_i$ for $F$ at weight $i$. The code sum therefore gives

$$
2^k\sum_{u\in C^\perp}Y_{|u|}=\sum_{x\in C}F(x)\le F(0)
$$

for the possibly extended code $C$. This uses the distance sign at every nonzero codeword.

Start the dual lower sum with $Y_0$. For each $1\le j\le\min(10,b,\lfloor M/6\rfloor)$ the $B=\binom bj$ sums of $j$ basis rows are distinct, also across groups. Their weights lie in $[1,6j]$. A column of degree $i$ contributes $v_i=\sum_{\ell\ {\rm odd}}\binom i\ell\binom{b-i}{j-\ell}$ to the group weight. For any $\beta\ge0$ the group total is at most

$$
U=\min\left\{\binom{b-1}{j-1}T,\ \beta T+m\max_{0\le i\le b}(v_i-\beta i)\right\}.
$$

Thus add at least $\max(0,B\min_{1\le i\le6j}(Y_i+a i)-aU)$ for any $a\ge0$. The scripts pick slopes using adjacent differences or secants and take extrema over the full ranges. There are no numerical optimization assumptions.

## 3. Replay

Run `python3 -I -B check.py` and `python3 -I -B audit.py` with Python 3.10 or later and assertions enabled. All exclusion arithmetic uses integers or fractions. The [primary output](certificate.txt) covers 1518, 6357 and 20675 pairs after Singleton, respectively. The [second implementation](audit.py) finds the threshold dimension by descending search, evaluates the sign polynomial pointwise, inverts its radial transform and uses a parity transform for the odd counts. It also exercises the batch rule on 26656 small examples. See [audit output](audit.txt) and the [selected UTC command history](trace/events.jsonl), including unsuccessful tests and earlier parameter estimates. The small examples illustrate the rule. The general argument in Section 1 proves it.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
