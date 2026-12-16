# PC-90112 · Strict finite contact excess

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

This offline checker addresses a finite comparison in [#1241](https://github.com/OpenRSI-Foundation/physics-commons/issues/1241). It certifies a packing of $n$ unit-diameter balls that strictly beats every $n$-site FCC packing. One finite example does not settle the question of eventual equality.

## Running the verifier

```sh
python3 -IS verify.py --self-test
python3 -IS verify.py --example-11 > eleven.json
python3 -IS verify.py eleven.json
python3 -IS verify.py --pentagon > ring.json
python3 -IS verify.py --geometry ring.json
python3 -IS verify.py ring.json
```

The last command intentionally exits with status 1. The seven-ball packing ties the FCC maximum. In standard mode `valid=true` requires valid geometry, agreement with the claimed count and a strictly positive margin over a certified FCC upper bound. All other inputs return `valid=false` and exit 1. The separate `--geometry` diagnostic reports `geometry_valid` and the exact count without a `valid` field. Its success alone makes no comparison claim. The JSON file cannot select the mode.

| Fixture | Contacts | FCC upper bound | Standard verdict |
|---|---:|---:|---|
| 5, triangular bipyramid | 9 | 8 exact | pass |
| 7, regular pentagonal bipyramid | 15 | 15 exact | reject |
| 11, triangular layers | 29 | 28 exact | pass |
| 12, triangular layers | 33 | 32 exact | pass |
| 38, truncated octahedron | 144 | 167 | reject |
| 201, truncated octahedron | 948 | 1022 | reject |

## Free clusters with algebraic distances

The input has keys `kind` (value `free`), `points`, `contacts` and a symmetric positive definite basis metric `gram`. Coordinates are basis coefficients. With the optional keys `polynomial` and `bracket`, entries can be arrays of coefficients in ascending powers of the same root. Integers and rational strings are constants. For example, `[-5,0,1]` and `[2,3]` select $\sqrt5$. The root implementation is shared in design with [PC-90013](../PC-090013/verify.py) and is included directly for offline execution.

We require a monic polynomial of degree 1 to 8, a strict sign change and a derivative interval excluding zero. Arithmetic is reduced modulo the polynomial. Vanishing remainders prove equality. Nonzero signs require rational interval separation with at most 512 bisections. A nonminimal polynomial or unsuitable bracket may prevent certification. The leading principal minors certify the metric. For each difference $w$ the sign of $w^T G w-1$ detects overlap, contact or separation. No distance tolerance enters.

For the pentagonal ring the first two unit edges have inner product $(\sqrt5-1)/4$. The squared diagonals are $(3+\sqrt5)/2$. The two apices are at opposite heights with squared height $(5-\sqrt5)/10$. There are five ring edges and ten apex-to-ring contacts. The apex separation squared is $2-2\sqrt5/5>1$.

For the twelve-ball example the middle layer has the six sites $(-i,-j,0)$ with $i,j\ge0$ and $i+j\le2$. Above and below it sit the same three-site triangle shifted by $(-1/3,-1/3)$ in triangular basis coordinates. The vertical basis length squared is $2/3$. Removing a corner of the middle layer gives the eleven-ball example. The known 29- and 33-contact structures are discussed by [Arkus, Manoharan and Brenner](https://pdfs.semanticscholar.org/f608/c8f213de83ef8c0ccf2a54993ad9ce4bfebe.pdf#page=3). The checker constructs and measures these fixtures directly.

## Why the FCC maximum is exact through 26

Work in unscaled even-sum integer triples, with nearest-neighbor vectors $v$ of squared norm 2. Use $a=(3,2,1)/8$ to orient each edge toward the endpoint nearer $a$. There are no ties since $a\cdot v$ is never an integer. Each nonzero site has a nearer neighbor. Indeed the sum of its two largest absolute coordinates is at least 2, while $|a\cdot v|<1$.

For any integer $m$ the reflection in $x\cdot v=m$ is $R(x)=x-(x\cdot v-m)v$. It preserves the lattice because $v$ has even coordinate sum and squared length 2. In every two-point orbit with just one occupied site, put that site on the side of the plane containing $a$. Leave every other orbit unchanged. This simultaneous operation preserves the site count and cannot decrease contacts.

To see this, count contacts between each pair of orbits. A fixed or doubly occupied orbit gives the same total against a reflected singleton by symmetry. For two distinct singly occupied orbits, moving to the same side weakly decreases separation. Their points remain distinct lattice sites, so a nearest-neighbor contact must still be a nearest-neighbor contact. Within-orbit contacts are unchanged.

Each nontrivial move strictly decreases the nonnegative integer potential $\sum_x\|8x-8a\|^2$ over occupied sites. If some occupied $p$ misses a nearer neighbor $p-v$, choose $m=p\cdot v-1$. The reflection interchanges these two sites and the operation strictly decreases that potential. Consequently some maximizer is closed under every move to a nearer neighbor. Such finite sets contain the origin.

The search starts at the origin and adds a site precisely when all its nearer neighbors are present. Every closed set is generated by adding its sites in increasing distance order, breaking nonadjacent ties arbitrarily. No already present neighbor of a new site can be farther away, by closure. Thus each increment is exactly the number of nearer neighbors of the added site. Bit masks deduplicate sets without changing this score. The search at size 26 has 21,460 sets and maximum 89. A separate connected-animal search up to translation checks sizes 1–6. For this independent check a disconnected optimizer is impossible, since moving a component by nearest-neighbor steps until immediately before its first collision creates a contact without losing any old one.

## Larger sizes

By [Strachan, Theorem 4](https://arxiv.org/pdf/2609.31331#page=5), $c_{\rm FCC}(n)\le 6n-6n^{2/3}/2^{1/6}$. For $n>26$ the code finds the least nonnegative integer $d$ with $2d^6\ge6^6 n^4$ and returns $6n-d$ as the upper bound. The margin is a lower bound on excess. A nonpositive margin here is inconclusive about the true excess. No claimed bound in an input file is trusted.
