# Exact adaptive purification of six Werner pairs to one

Qingyun Qian and Huai-Ming Yu

For [PC-90492](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90492), the maximum acceptance at conditional fidelity at least $99/100$ is
$$
 \boxed{P_*=\frac{74214119408}{78750984375}=0.942389736420358\ldots}.
$$
The lower and upper certificates can be checked independently. [gates.json](gates.json) supplies two adaptive Clifford circuits and [replay.py](replay.py) evaluates their action on every input. [dual.cpp](dual.cpp) exhausts a single supporting functional with a Fourier recursion. The separate discovery calculation [frontier.cpp](frontier.cpp) produces the entire upper boundary and the two protocols, but is not needed to certify the optimum from those protocols.

The result is for the precise class in [proposal #3704](https://github.com/OpenRSI-Foundation/physics-commons/issues/3704) as accepted. In particular the fidelity is averaged over **all** accepted outputs. No unrestricted LOCC converse is asserted. For background see [enumeration of bilocal Clifford protocols](https://arxiv.org/abs/2103.03669), [graph-code distillation](https://arxiv.org/abs/2303.11465), [adaptive two-way purification](https://arxiv.org/abs/quant-ph/0702156) and [shared randomness](https://arxiv.org/abs/2607.21555). We retain all measurement parities and allow a new Clifford decision at every vertex.

## 1. From physical protocols to a finite recursion

Identify a product of Bell states with a binary Pauli vector $e$ on one side of perfect pairs, ignoring phase. On each pair the labels $I,X,Z,Y$ correspond to bits $(x,z)=(0,0),(1,0),(0,1),(1,1)$. Use $[u,v]=u_x\cdot v_z+u_z\cdot v_x$ modulo two. With $D=30^6=729000000$ the input has integer mass $27^{6-\mathrm{wt}(e)}$ where weight counts nonidentity sites. Throughout write $P_c=DP$ and $J_c=DJ$, with $J$ joint acceptance and target overlap.

A bilocal Clifford $U\otimes\bar U$ fixes the product of perfect pairs and conjugates the Pauli label by the symplectic action of $U$. This follows by putting the error on Alice's side. Pauli corrections shift labels by known vectors. Both effects can be tracked in a classical frame. Measuring both halves of a pair in Z reveals its $x$ bit by outcome XOR. The other recorded bit is an independent uniform bit conditional on every Bell label. This follows from the two equal probabilities in each Bell state and the fact that on each input label the output before measurement is still a product of Bell states. Thus extra bit dependence is already covered by probabilistic mixtures. A fixed Pauli shift merely relabels the two results and translates the remaining error frame. It cannot increase the maximum of a linear score.

Any round removing several pairs can remove them successively, ignoring early results until the end of that round. At an early accepting leaf measure and remove all pairs except the prescribed output, ignoring the newly available data. An abort can be padded similarly. If the protocol leaves only one pair, a further bilocal Clifford merely permutes correctable labels. Therefore optimization of any linear score with positive coefficient of $J$ reduces exactly to a binary tree of five single-pair measurements, then abort or choose the most probable label for Pauli correction. Outcomes at different nodes may select completely different future subtrees.

On $m>1$ pairs choose any nonzero Pauli $a$ as the preimage of Z on the removed pair. Parity $b$ tests $[e,a]=b$. Choose a mate $t$ with $[t,a]=1$ and a symplectic frame $R$ for the complement of their span. The conditional masses of retained labels, **without dividing by the outcome probability**, are
$$
 Q_b(v)=Q(Rv+b t)+Q(Rv+b t+a). \tag{1}
$$
The discarded bit is unobserved. Here and below binary vector addition is XOR. Every such test is realizable. Complete $a,t$ to a symplectic basis and reduce that basis to the standard frame with H, S, CX as detailed in §2. Any different choice of quotient coordinates is a symplectic transformation plus a known translation conditional on $b$, absorbable into the next Clifford and correction decisions. This proves both sufficiency and completeness of the recursion. No independence assumption about the retained pairs is made.

## 2. Attaining circuits

Use paths starting at the string r. Each node of [gates.json](gates.json) lists Alice's gates in execution order with zero-based pair indices. Bob uses their complex conjugates, in particular $S^\dagger$ for Alice's S. Measure both halves of the last pair in Z, drop the pair and append the XOR to the path. At a leaf abort or apply the indicated Pauli on Alice's remaining qubit. No additional quantum systems are used.

The compact versions [low.txt](low.txt) and [high.txt](high.txt) use adjacent bits $x_i,z_i$ starting at the low end of a nonnegative integer. At each measurement take the lowest set bit of $a$, choose its other bit on that pair for $t$, then in order use the standard basis vectors $e_j$ on all other pairs modified to $e_j+[e_j,a]t$ as columns of $R$. These retain their mutual symplectic products and commute with $a,t$. The columns $(R,t,a)$ are a symplectic frame. To reduce a pair of columns, turn nonzero components of the first into X with H and S. Make X at the pivot by CX if necessary and clear remaining X components with pivot-controlled CX. Its partner has a Z component at that pivot. On other sites turn its nontrivial factors to Z and clear them with CX targeting the pivot. HSH on the pivot can clear the partner's extra X while preserving the first column. Continue on the untouched complement. [replay.py](replay.py) asserts the final identity frame and runs the resulting gates directly, without using (1) for the mass computation.

Every input is replayed in each circuit. The integer totals are

| Tree | $P_c$ | $J_c$ | Conditional fidelity |
|---|---:|---:|---:|
| low | 679704704 | 674782528 | 0.99275836 |
| high | 688746304 | 681410720 | 0.98934937 |

Choose low with probability $100027/518525$ and high with probability $418498/518525$. This is a single initial random draw. The high tree alone falls below target, which is permitted inside the mixture. Exact arithmetic gives $P=P_*$ and $J=204088828372/218752734375=(99/100)P_*$. See [replay output](replay.txt).

## 3. Independent upper certificate

For every deterministic policy we prove
$$
 282550 J_c-207131 P_c \ \le\ 49871888242176 .\tag{2}
$$
The same holds for any mixture by affinity. Since $282550(99/100)-207131>0$, a feasible output satisfies
$$
 P\le \frac{100\cdot49871888242176}
 {30^6(99\cdot282550-100\cdot207131)}=P_* .
$$
Both circuits saturate (2). The exact finite proof of (2) uses only [dual.cpp](dual.cpp) and the recursion here.

### Independent representation of the state

Use first the $m$ X bits, then the $m$ Z bits. After $k=6-m$ tests keep
$$
 F(v)=2^k\sum_e Q(e)(-1)^{[v,e]}.
$$
The initial transform is $T(v)=30^{6-w}26^w$ at Pauli weight $w$. Indeed the local transform at a nonzero character is $27+1-1-1=26$. A child on parity $b$ has transform
$$
 F_b(v)=F(Rv)+(-1)^b F(Rv+a) .\tag{3}
$$
This follows by inserting the parity indicator, with its factor one half absorbed by $2^{k+1}$. The complement $R$ can be any symplectic section in $a^\perp$ modulo $a$. Changing the representative by $a$ only translates the output label on the odd child. The implementation chooses a symplectic pair in the perpendicular space, adds both vectors to the list of perpendicularity constraints, and repeats until the required dimension is reached. Its loops take the first possible pair in descending binary order. The only radical before each such selection is the span of the measured checks, so a pair exists whenever another pair is required.

At the final single pair write $(t,x,y,z)$ for the four entries of $F$ in index order. Its total mass is $t/32$. The maximum single-label mass is
$$
 \frac{t+\max(z+|x+y|,-z+|x-y|)}{128}
$$
by the four signs of the inverse transform. Consequently the leaf score times 128 is the larger of zero and
$$
 282550[t+\max(z+|x+y|,-z+|x-y|)]-4\cdot207131\,t.
$$
At every internal node maximize the **sum** of the two child scores over nonzero $a$. Each separate maximization is legitimate because the subtree is chosen after seeing the parity. This proves the recursion by backward induction.

### Exhausting the first two measurements

The first check can be $Z$ on the first $w$ pairs for $1\le w\le6$, since the inputs are invariant under permutations and independent one-pair Clifford relabelings. For a fixed first sign, lift any next check to a commuting vector $b$ independent of the first. On the first $w$ sites use local permutations fixing Z to change each Y to X. Permute these sites to obtain $x$ X's, $z$ Z's, then identities. Commutation requires $x$ even. On the remaining sites the nonzero factors can be turned to X and moved to the front, giving $t$ such factors. Loop over
$$
 x=0,2,\ldots\le w,\qquad 0\le z\le w-x,\qquad 0\le t\le6-w,
$$
omitting $b=0$ and $b=a$. Keeping equivalent lifts twice is harmless. These are symmetries of the input and of the first tested character, so this list is exhaustive at each first outcome. For the two signs $s,r\in\{1,-1\}$, the next table on any symplectic section of the joint quotient is
$$
 T(v)+sT(v+a)+rT(v+b)+srT(v+a+b).
$$
Both signs of the **second** character are summed before optimizing $b$. This prevents dependence on a result that has not yet been observed. The first signs are optimized separately. After these two checks the program examines all 255, 63 and 15 nonzero vectors on respectively four, three and two remaining pairs, on both children every time. It uses no orbit cache in that recursion.

### Exact output

There are 222 choices of first weight, first sign and second representative together, giving 444 four-pair nodes. The maximizing scores after the first test, divided by the common internal scale 128, are

| First weight | Even | Odd | Sum |
|---:|---:|---:|---:|
| 1 | 44921186838528 | 3208656202752 | 48129843041280 |
| 2 | 43868961357312 | 5710716211200 | 49579677568512 |
| 3 | 41708010140160 | 7656161350656 | 49364171490816 |
| 4 | 40070222599680 | 9801665642496 | **49871888242176** |
| 5 | 38313850498560 | 11320653646848 | 49634504145408 |
| 6 | 36226984754688 | 13622653943808 | 49849638698496 |

This gives (2). All arithmetic used for the support bound is integral. Absolute transform entries are bounded by $32D$, and all scaled objective terms and their differences fit signed 64-bit integers, since $128D(282550+207131)<2^{63}$. The raw report is [dual.txt](dual.txt). A separate build with undefined-behavior checks reproduces the table.

## 4. How the two witnesses and the slope were found

The discovery program uses direct probability masses in (1). Each final branch supplies the segment from abort to its best corrected point. Each measurement option takes the Minkowski sum of the two child polygons. Take the convex hull of the union over measurements. This captures shared random choices because any random choices made later can equivalently be pre-sampled for every possible history. Keeping just the upper boundary is sufficient for every score increasing in $J$. Merge decreasing edge slopes for a Minkowski sum and discard non-upper turns with exact cross products. Coordinates never exceed $D$ and the cross-product magnitude is at most $2D^2<2^{63}$.

For the first three nonempty prefixes the discovery search caches isomorphic measured histories. Stack $k$ lifted independent commuting checks as rows, together with their $k$ syndrome bits. A change of row basis acts simultaneously on the syndrome and each site's two binary column vectors. At one site, all ordered column pairs spanning the same subspace are equivalent under $\mathrm{GL}(2,2)$, including ranks zero and one. These transformations are single-pair symplectic. Sort the six subspace masks and minimize the resulting key, including the transformed syndrome, over $\mathrm{GL}(k,2)$. Equal keys give an input symmetry and row operation mapping one conditional problem to the other. Future quotient frames may differ by a Clifford and a shift, already free. The cache stores only the frontier. Decision trees are extracted on the actual branches by recomputing optimal actions.

[frontier.csv](frontier.csv) lists 11 upper vertices in integer counts. The segment crossing $100J_c=99P_c$ has reduced slope $207131/282550$. At this slope the low and high trees break support ties toward the smaller and larger acceptance respectively. The independent certificate in §3 checks just the slope needed for the question. It does not rely on the full-frontier cache or any floating-point optimization.
