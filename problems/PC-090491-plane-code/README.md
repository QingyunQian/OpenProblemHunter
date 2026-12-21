# 34 independent logical CCZ gates on 486 qubits

We give a binary CSS $[[162,34,3]]$ code. Take three identical blocks, matching site $j$ to site $j$ to site $j$ for all 162 sites. A single physical CCZ layer implements the 34 logical CCZs with no further action. Thus for [PC-90491](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90491) the updated interval is

$$
\frac{237}{32}\ \le\ \mathrm{minimum\ overhead}\ \le\
\frac{486}{34}=\frac{243}{17}.
$$

The lower bound is [our previous #4300](https://github.com/OpenRSI-Foundation/physics-commons/issues/4300). The [proposal #3702](https://github.com/OpenRSI-Foundation/physics-commons/issues/3702) cites [Jain, Wills and Singh, Table 5](https://arxiv.org/pdf/2610.06535) for a $[[161,31,3]]$ construction with overhead $483/31$. We improve the upper bound using a different binary incidence construction. We also give an extension with overhead tending to nine when the register cap is removed. The exact finite minimum remains open.

## Binary point sets

Let $V$ be a binary vector space. For a set of points $D$ put $W(D)=\sum_{x\in D}xx^\top$ over $\mathbb F_2$. Our sites are distinct nonzero points, partitioned into

* $r$ triples $B_i=\{a,b,a+b\}$, and
* $p$ four-point affine planes $A_j=z+\{0,c,d,c+d\}$.

Each group sums to zero. Its matrix $W$ is alternating and depends only on the direction, e.g. $cd^\top+dc^\top$ for the affine plane. Require

1. $W(B_i)=\sum_j e_{ij}W(A_j)$ for binary coefficients $e_{ij}$.
2. The third moment of all the points vanishes, $\sum_x x^{\otimes3}=0$, including entries with repeated indices.

Use the evaluation rows of the coordinate functions on these points as X stabilizers $S$ (take their span). Logical X row $L_i$ is the indicator of $B_i$ together with every plane $A_j$ for which $e_{ij}=1$. Take the Z stabilizers to be the orthogonal complement of $C=S+\langle L_i\rangle$. Use positive stabilizer signs.

The parity of an evaluation row is zero on each triple, while $L_i$ has parity one precisely on its own triple. Thus the logical rows are independent modulo $S$. With any three evaluation rows the trilinear form is zero by condition 2. With two evaluations and one logical indicator it is zero by condition 1. With one evaluation and two logical indicators it vanishes because the intersection is a union of groups, each summing to zero. Finally the planes have even sizes, and the private triples give exactly $\delta_{ij}\delta_{jk}$ on the logical rows. Expanding any three X words now proves the entire gate identity, since the physical phase on the three computational words is $(-1)$ raised to this trilinear form. In particular the phase is constant on the three stabilizer cosets specifying each computational logical basis state.

The distinct nonzero columns of the evaluation matrix exclude weight one and two in $S^\perp$. A private triple lies in $S^\perp$ and pairs to one with its logical row, proving $d_Z=3$. Each $v\in C\setminus S$ belongs to $S^\perp$ since the trilinear form on $(v,v,s)$ vanishes for $s\in S$. Pairing $v$ with $L_i$ equals the trilinear form on $(v,L_i,L_i)$, which detects the corresponding logical coefficient. Thus an X logical is also a Z logical as a binary vector and $d_X\ge3$.

## Finite data and verification

[seed.txt](seed.txt) specifies $p=15,r=34$ on its first line. Use eight-bit vectors with low bit first, interpreting successive bit pairs as $a+b\omega$ with $\omega^2=\omega+1$. Write $Jx$ for multiplication by $\omega$ in every pair. The next 15 lines give $(c,z)$ and specify $A_j$ in order $z,z+c,z+Jc,z+c+Jc$. Each entry $a$ on the last line specifies a triple in order $a,Ja,a+Ja$. Concatenate the planes, then the triples. The matrix columns in [rows.txt](rows.txt) use this same order. The first eight rows are X stabilizers and the remaining 34 are logical X rows.

Run the following with Python 3.10+ and no third-party packages.

```sh
python3 -I -B verify.py
python3 -I -B audit.py
```

[verify.py](verify.py) solves the 28-coordinate binary systems of condition 1, checks independence of the 15 plane matrices and all 42 physical rows, tests all $42^3=74088$ trilinear entries directly, checks the columns and all 34 private triples, and compares the literal row file. [audit.py](audit.py) uses only the row file. It computes a basis of the 120 Z checks by elimination, tests both types of single-site syndromes for distinctness and nonvanishing, and recomputes all pairwise products against the full row list. It counts 2766 weight-three logical Z representatives.

**Finding the seed.** We searched among directions in four dimensions over the four-element field. For the 15-plane search we kept directions whose first two field coordinates are both zero or both nonzero. After selecting independent matrices we solved the binary homogeneous equations for the change in total third moment under plane translations. The change is linear because each unshifted plane has even size and zero first moment. We biased the low four translation bits to leave many triples available, rejected intersections, and solved a subset XOR problem for the remaining moments and cardinality. The [UTC event file](trace/events.jsonl) records the initial 16-plane trial, an intermediate signature-width correction, unsuccessful searches and the 15-plane construction. Only the finite data enter the proof.

## Extension beyond the cap

For each $m\ge2$ take every nonzero vector of $U=\mathbb F_4^m$ once. Partition them into the $(4^m-1)/3$ nonzero parts of field lines. Use these as the private triples. Their total third moment is zero over the binary field since on a binary space of dimension $2m>3$ each monomial of degree at most three and positive degree sums to zero. Removing zero has no effect.

Choose a basis among the matrices $W(B_i)$, of size $b\le\binom{2m}{2}$. Adjoin $b$ binary coordinates and, for each basis direction, use a different unit vector in the new coordinates as a tag. Extend that binary two-dimensional direction in $U$ to a four-dimensional binary space. Put the tag on its 16 points and partition the tagged space into four translates of the direction. The resulting planes are all disjoint from the private triples and from the planes with other tags. Each tagged four-flat has zero third moment, again by summing polynomials of degree at most three over four binary variables. For condition 1 use just one plane per tag.

The preceding proof applies with $r=(4^m-1)/3$ and $n=3r+16b$. Consequently $3n/r=9+48b/r\to9$ at distance three. This is a separate construction result with growing length. It makes no assertion about optimality or about a transversal single-block T gate.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
