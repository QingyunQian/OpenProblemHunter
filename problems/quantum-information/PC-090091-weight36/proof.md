# Excluding weight 36 in the frozen 1080-qubit bicycle code

The claim is $38\le d_X=d_Z=d\le48$ for the matrices of
[PC-90091](https://openrsi.foundation/openrsi-physics/commons/p/PC-090091/).
This is a partial result. It strengthens the lower bound of
[Yu and Qian, #3486](https://github.com/OpenRSI-Foundation/physics-commons/issues/3486)
from 36 to 38. The upper bound is unchanged. The search starts from scratch
at cap 36. Its correctness does not require trusting an earlier search.

## Instance and reductions

Use $G=\mathbb Z_{18}\times\mathbb Z_{30}$ and coordinates
$540t+30i+j$, with $t=0$ for $U$ and $t=1$ for $V$. Take
$$
a=((15,0),(0,13),(0,14)),\qquad b=((0,23),(9,0),(17,0)).
$$
Check $X_g$ occupies $U_{g+a_i}, V_{g+b_i}$ in this order, and $Z_g$
occupies $U_{g-b_i},V_{g-a_i}$. Each list is indexed from zero.
The pinned [audit](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/verify_all.py)
constructs both matrices, compares the frozen file digests and verifies
the following facts on each full run.

* Both ranks are 538. The matrices commute in the CSS sense, so $k=4$.
  Within either type, distinct rows meet at most once. Every qubit is in
  three rows of each type, hence every vector with zero opposite syndrome
  has even weight.
* The map $(t,g)\mapsto(1-t,-g)$ exchanges the two check systems.
  It identifies their two distance problems. The
  [published weight-48 X support](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt)
  and its image have zero opposite syndrome and raise the same-type
  ranks to 539. For a CSS code either nontrivial component of a mixed
  logical gives a pure logical of at most the original weight.
* With no $U$ sites the Z equations split by first coordinate modulo
  three into three 180-variable systems. Each kernel has dimension
  12 and exhaustive enumeration of its 4095 nonzero words gives
  minimum 66. A weight at most 36 X logical must use $U$.

Suppose such an X logical exists. Choose $L$ minimizing the pair
$(|L|,|L\cap U|)$ lexicographically among X logicals. Any translate
is still a minimizer. For a subset $S$ on the path to $L$, adding an
X stabilizer to $L$ cannot improve either coordinate lexicographically.
For one X row this forbids four selected sites, or three selected sites
of which at least two are in $U$. Also a nonempty closed $S$ (zero Z
syndrome) must be $L$ itself. Otherwise either $S$ is a smaller logical
or deleting this stabilizer leaves one. At closure the checker tests the
four pairings with a complement of $\operatorname{row}H_Z$ in
$\ker H_X$. All vanish exactly for an X stabilizer.

The root and splitting rules follow
[the preceding proof](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090091-bb1080-4-distance-bound/proof.md).
For a selected $U$ qubit $q$, let $m_i$ be the largest slot of a selected
partner in the Z row containing $q$ in slot $i$, or zero if absent.
Translate a maximizer of $(m_1,m_2,m_0)$ in $L$ to site zero. In that
order, branch first on its three rows. They intersect only at the root.
At any split the chosen row is odd on $S$ and must be hit again. Try
its free sites in descending slot order and exclude all earlier siblings
on descent. The child indexed by the largest free slot used in $L$
preserves the path, even if $L$ uses several slots. After these first
three choices the maximum score is fixed. A larger partial score or
a pair violating its first digit cannot extend to the rooted minimizer.
Subsequent splits choose an odd row of least available size. Ties and
packing use decreasing graph distance of Z rows from the three root
rows, breaking ties by increasing original row number.

## Two additional pruning rules

### Sum of two stabilizers

For overlapping X rows $u,v$ let $D=u\mathbin{\triangle}v$. It has size
ten and $|D\cap U|$ is four or six according as the common point is in
$U$ or $V$. The branch is impossible whenever
$$
 |S\cap D|>5\quad\text{or}\quad
 |S\cap D|=5,\quad 2|S\cap D\cap U|>|D\cap U|.
$$
Indeed the two counts cannot decrease on passing to $L$. Toggling $D$
would improve the minimizing pair. It suffices to find any one such
pair. The reader uses pairs incident to the last choice, with their
shared point unselected, so that the two selected counts add directly.
It may miss some valid prunings. This affects only tree size.

### Charging by the number of distinct owners

Let $F$ consist of sites still free after the preceding single-site
filters. Greedily pack odd Z rows $r$ with disjoint free sets
$C_r=r\cap F$. An empty odd free set is already impossible. Write
$P$ for the packing, $R=\bigcup_{r\in P} C_r$ and
$e=36-|S|-|P|$. The completion must include at least one point in
each $C_r$, so negative $e$ is impossible and at most $e$ new points
can be outside $R$.

An even Z row $x$ with $x\cap R=\{q\}$ is private to $q$. Its owner is
the unique $r\in P$ with $q\in C_r$. For each $r$, mark one actual
completion point in $C_r$. Every private row of a marked point has
to be hit by at least one new point outside $R$. Choosing additional
points inside $R$ cannot help such a row. The earlier packing test counts
these required rows, allowing at most $3e$ overall and at most $e$ for
one marked point by pair uniqueness.

For $j\in F\setminus R$ define $c_j$ as the number of **distinct owners**
of private rows containing $j$. Among the required rows hit by $j$, at
most one can have a given owner. Indeed the marked point $q$ for that
owner is unique. Two such rows would share both $j$ and $q$.
For each private row $x$ put
$$
 h_x=\max_{j\in x\cap(F\setminus R)} c_j,\qquad
 a_x=6/h_x .
$$
Use infinite charge when the maximum is empty. Otherwise $h_x$ is one,
two or three. Assign every required row to one of its actual outside
repairs. The sum of charges assigned to $j$ is at most $c_j(6/c_j)=6$
when $c_j>0$ and zero otherwise. A necessary condition is therefore
$$
 \sum_{r\in P}\min_{q\in C_r}
       \sum_{x\text{ private to }q} a_x\ \le\ 6e .
$$
An infinite cost eliminates that particular candidate. The reader uses
a cost above $6\cdot36$ in this case. The test only needs the other
two Z neighbors of each free site of a packed row, since the packed row
itself is odd. Counting how often these neighbors occur and testing
evenness identifies the private rows and their owners. The reader
examines all free points of each private row except its unique point in
$R$. Its count of distinct owners includes private rows of candidates
that need never be marked, which can only weaken the bound.

## Checking the complete partition

Each visited support has a preorder bit, one for a split and zero for a
leaf, packed low bit first. The reader reconstructs the free sets, branch
order, labels and leaf tests. It rejects unjustified closures, invalid
splits, truncation, nonzero padding and extra bytes. A nontrivial logical
at a closed leaf prevents success. The two new tests are implemented
separately by the [producer patch](generator.patch) and the
[reader patch](patch_reader.py). Only the reader decides validity.

Start at depth one. On reaching depth eight, assign the next consecutive
index from zero **before** consuming its bit. Part $i$ owns indices
congruent to $i$ modulo 24. Visits it does not own consume no bits and
return immediately. The preorder bits above this frontier are stored
and compared across all 24 replays. Given identical upper bits, every
upper node, its ordered children and its frontier indices are the same.
All changes below a frontier entry are local and undone on return.
Thus every subtree is checked once. As a further check the common upper
bits by themselves are replayed with a part number larger than all the
frontier indices. Subtracting 23 copies of that upper tree from the
summed counts gives the number of distinct visits in one complete
traversal. Acceptance never uses an estimated fraction of the tree.

The common prefix has 4,438 bits and the frontier has 10,648 entries.
The checked traversal contains **5,591,763,826** nodes after the prefix
adjustment. [result.txt](result.txt) lists the per-part counts and SHA-256
identifiers.

|Reader outcome|Nodes|
|---|---:|
|Split|1,496,629,985|
|Root symmetry|111,385,324|
|Empty odd row|23,678,127|
|Earlier packing and private-row tests|1,808,384,125|
|Two-row stabilizer|40,163,292|
|Charge by distinct owners|2,111,522,795|
|Zero syndrome, all stabilizers|178|

The induction is over the checked bits. An optimal translate has a path
through every split and cannot meet any of the proved exclusions. It
would have to appear at a closed nontrivial leaf. All parts pass with
zero such leaves. This excludes all weights through 36 and parity
excludes 37. Equality of the sectors and the two weight-48 witnesses
complete the stated interval. The remaining possibilities are
$38,40,42,44,46,48$.
