# A connected family with one large block of exceptional columns

For every odd $\ell\ge3$, put $m=\ell^2$. We construct a connected presentation of a
$[[5\ell^2+1,1,\ell]]$ stabilizer code. Each generator has weight at most four and
each physical qubit occurs in at most four generators.

For the displayed presentation, the displayed Pauli axes and the minimal marked set
in the symplectic double, the exceptional columns form one block of rank $4m-1$.
One vector in every systematic correction basis must use at least $2m-6$ unmarked
coordinates. Thus neither the block estimate nor the local correction estimate of
[Zhang and Cui, equations (1) and (3)](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md)
yields a square-root bound directly on these data. Their single-rank estimate (2)
also has a linear rank term.

This is a comparison of sufficient conditions on a presentation. It leaves open
other choices of generators, axes or marked coordinates. The construction itself
gives a separate, elementary proof of the distance.

## An auxiliary stabilizer state

Work over $\mathbb F_2$, suppressing Pauli phases. Write the binary generator
matrix as $[T\mid D]$, with $T$ recording $X$ and $D$ recording $Z$. A simultaneous
one in the same row at a site represents $Y$. Use $L=4m+1$ auxiliary qubits and
$L$ auxiliary rows indexed cyclically from $0$ to $4m$. Write $e_j$ for a row-index
unit column and set $s=2m+1$. Start with
$$
 D_i=e_i+e_{i+1},\qquad T_i=e_{i+s}.
$$
The matrix $TD^t$ is symmetric. Its nonzero offsets are $s$ and $s-1$, negatives
of each other modulo $L$. Hence the rows commute. The generator matrix $[T\mid D]$ has full row rank
because the initial $T$ is a permutation matrix.

For a pair of distinct sites $i,j$, the operation
$$
 T_i\gets T_i+D_j,\qquad T_j\gets T_j+D_i
$$
preserves both properties. It is invertible and adds the symmetric matrix
$D_jD_i^t+D_iD_j^t$ to $TD^t$. Apply it in the following two rounds.

1. Use pairs $(j-1,j+2m)$ for $j=0,2,\ldots,2m-2$, with $-1$ read as $4m$.
2. Use pairs $(i,i+1)$ for $i=0,2,\ldots,4m-4$.

Write $P=\{0,\ldots,4m-3\}$ for the sites paired in round 2 and $p(i)$ for
the partner of $i\in P$. Denote the intermediate columns after round 1 by
$T_i^{(1)}$. In each first-round pair the two labels $j+2m,j$ become
$j+2m+1,j-1$, respectively. Consequently each $T_i^{(1)}$ is a unit column
whose index is $i+s$ or $i+s\pm1$ modulo $L$. Counting multiplicities gives

- zero copies of each even label from $0$ to $4m-2$,
- two copies of each odd label except $2m-1$, which occurs once,
- two copies of $4m$.

For $i\in P$ the final column is $T_i=T_i^{(1)}+D_{p(i)}$. Its three entries
are distinct since $s=2m+1$ and $m\ge9$. Exactly one belongs to the two-element
support of $D_i$. The physical site therefore has pattern $(2,1,1)$, with $X$
repeated. The remaining three sites have pattern $(2,1,0)$.

To check row weights, each row initially meets two sites via $D$. The
intermediate unit columns contribute the multiplicities just listed at disjoint
sites from those two. Each second-round pair $(i,i+1)$ adds one new physical
incidence at rows $i$ and $i+2$, since the common row $i+1$ already occurs at
both sites. This adds two at each interior even row $2,4,\ldots,4m-4$, one at
$0,4m-2$ and zero elsewhere. Every weight is at most four. In particular
$h=4m-1$ has $T_h=e_{2m-1}$, and row $2m-1$ has weight three. The $D$ incidences
alone connect the auxiliary rows and qubits in a cycle. The $L$ independent
commuting rows define a stabilizer state.

## Connecting a square patch

Index the qubits of an $\ell\times\ell$ square by $(r,c)$ with
$0\le r,c<\ell$. A plaquette at $(r,c)$ uses the intersection of the grid with
$\{r,r+1\}\times\{c,c+1\}$. Take the following checks.

- For $0\le c\le\ell-2$ and $-1\le r\le\ell-1$, take an $X$ plaquette when
  $r+c$ is odd.
- For $0\le r\le\ell-2$ and $-1\le c\le\ell-1$, take a $Z$ plaquette when
  $r+c$ is even.

These are the rotated surface code checks. Opposite types overlap in zero or
two qubits by the parity and boundary rules. At each fixed $c$, the $X$ plaquettes
partition columns $c,c+1$ into disjoint supports, since consecutive chosen
starting rows differ by two and truncation covers both ends. An $X$ dependency
is therefore zero by considering the leftmost column it meets. The same reasoning
using the topmost row applies to $Z$. There are $(\ell-1)(\ell+1)/2$ checks of
each type, so the patch encodes one qubit. The plaquettes connect the grid and
both the row weights and the site incidences are at most four.

A full column of $X$ and a full row of $Z$ commute with all checks and intersect
each other once. Consecutive columns of $X$ are equivalent by the partition
property, as are consecutive rows of $Z$. These two anticommuting classes span
the logical Pauli space. Every nontrivial logical must therefore meet every row
or every column, proving distance $\ell$.

At $q=(0,0)$ only the weight-two $X$ boundary check $C$ and one weight-four
$Z$ check occur. Apply one controlled-$Z$ gate on $h,q$ to the product of the
auxiliary state and the patch, conjugating all generators. The only changes are
an extra $Z$ on $q$ in auxiliary row $2m-1$ and an extra $Z$ on $h$ in $C$.
The affected weights become four and three. The incidences at $q,h$ become
three and four. The presentation is connected and still encodes one qubit.

Under inverse conjugation any nontrivial logical has a nontrivial logical on the
patch, since the auxiliary stabilizer has full rank. Outside $q$ the patch
support is unchanged, and if the inverse image acts on $q$ the conjugated pair
$h,q$ still has at least one nonidentity. The final distance is at least $\ell$.
An interior row of $Z$ attains it.

## The marked block and the weight of a systematic vector

Use $T,D$ now for the full coupled presentation and form
$H_X=[T\mid D]$, $H_Z=[D\mid T]$. Let $B$ consist of exactly the coordinates
where the column of $H_X$ has weight greater than two, and write $U$ for the
others. The marked set $B$ consists of the first-copy positions for $i\in P$
and the second-copy position for $h$.
Indeed the new $Z$ incidence from $C$ makes $D_h$ have weight three, while the
two column weights at $q$ are one and two. On the marked set $B$ the columns
of $H_Z$ are precisely
$$
 e_i+e_{i+1}\quad(0\le i\le4m-3),\qquad e_{2m-1}.
$$
The first $4m-2$ columns are the edges of a path on rows $0,\ldots,4m-2$.
They are independent and span its even-parity subspace. The final unit column
raises the rank to $4m-1$. Consecutive path columns share a given row, and the
unit column shares a row with this path, forcing one block in the block test.

Since the marked columns are independent, a basis of the restricted $Z$ row
space with an identity submatrix must realize every unit vector on $B$.
Consider the vector realizing the edge $j=2m-2$. Let $\alpha_i$ denote its
auxiliary row coefficients. Its prescribed restriction requires
$$
 \alpha_i+\alpha_{i+1}=[i=j]\quad(i\in P),\qquad \alpha_{2m-1}=0.
$$
In particular $\alpha_0,\ldots,\alpha_{2m-2}$ all equal one, and
$\alpha_{2m-1},\ldots,\alpha_{4m-2}$ all equal zero.

For every $i\in P$, the second-copy coordinate is in $U$ and its column of
$H_Z$ is $T_i^{(1)}+D_{p(i)}$, supported entirely on auxiliary rows. The odd
labels $1,3,\ldots,2m-3$ occur twice each among all intermediate unit columns.
These give $2m-2$ ones before round 2. Excluding the three sites outside $P$
loses at most three, and adding the partner columns can flip only the position
with $p(i)=j$. At least $2m-6$ ones remain on these unmarked coordinates,
independently of all free coefficients. Thus the required systematic-vector
weight grows linearly in the total number of qubits.

## Finite checks

[The script](90155sample.py) constructs the coupled presentation, checks rank,
commutation, connectivity, row and site bounds, and verifies the marked rank.
For the specified pivot it enumerates the four choices of the two free auxiliary
coefficients and records the minimum weight on the matched second-copy
coordinates alone. The distance argument above is analytic.
[Sample output](90155example.txt) is included. On a remote CPU with Python 3.10
or newer, run the following command with assertions enabled.

```sh
python3 90155sample.py
```
