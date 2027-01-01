# PC-3015 · A 7/6 anomaly-ratio bound for semisimple gauge theories and a separate bound for the SO(N) record family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Upper bound of 5/4 on the central charge ratio a/c of interacting four-dimensional N=1 superconformal field theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-003015/)

**Partial result**

The strictly one-loop asymptotically free semisimple class with elementary chiral charges in $[1/3,1]$ and uncorrected anomaly matching obeys $a/c\le 7/6$ at arbitrary rank and multiplicity, including matter charged under multiple simple factors. For the SO(N) family with $1/2\le R_S\le1$, $R_{q_i}\ge1/3$ without any upper cutoff, and one-loop coefficient nonnegative, I prove $a/c<5/4$. Gauge singlets of charges in [1/3,1] are allowed. The arguments require no superpotential enumeration.

The exact R-anomalies must be computed from the gauge presentations as stated. Unitarity alone gives no such window for gauge-charged elementary fields. Accidental corrections, arbitrary flipping fields, different charge ranges and non-Lagrangian theories are not exhausted. The revision treats the low-index symmetric squares and their duals separately in §§3–4. The two bounds are unchanged.

## 1. Two bounds

Write $r_i$ for the scalar R-charge of an elementary chiral superfield, and use a basis diagonalizing the exact R-symmetry. The hypotheses below require that the exact linear and cubic R-anomalies are given by the indicated field list, with vanishing mixed gauge-gauge-R anomaly for each gauged simple factor. The gauge theories must be gauge-anomaly free.

**Theorem 1.** For a unitary four-dimensional $\mathcal N=1$ SCFT with a semisimple gauge presentation strictly asymptotically free at one loop in each factor, and $1/3\le r_i\le1$ for every chiral multiplet, one has
$$a/c\le 7/6.$$
There is no bound on rank, number of gauge factors or multiplicities. Tensor products of representations across factors are allowed. There is no hypothesis about which superpotential terms generate the fixed point.

**Theorem 2.** Take $\mathfrak{so}(N)$, $N\ge5$, one traceless symmetric tensor $S$, $F$ vectors and any number of singlets. Assume the one-loop gauge coefficient is nonnegative, $1/2\le r_S\le1$, each vector has $r_q\ge1/3$, and singlets have charges in $[1/3,1]$. Then $a/c<5/4$, **without an upper bound on any vector charge**. This includes the charges of the record theory of [Cho et al.](https://arxiv.org/pdf/2408.02953), §4.7, which has $r_q=3/2$ and consequently lies outside Theorem 1.

These statements constrain the search for counterexamples. The elementary-field charge hypotheses are substantive. They do not follow from chiral unitarity, which applies to gauge-invariant primaries.

## 2. Reduction to representation theory

Let $D$ be the dimension of the gauge algebra. For each irreducible multiplet of dimension $d_i$ write $x_i=1-r_i$. Define
$$c_i=\sum_\alpha\frac{C_2(R_{i,\alpha})}{C_2(\mathrm{adj}_\alpha)},$$
where the sum is over simple factors. This lower-case indexed quantity is a Casimir ratio, distinct from the central charge $c$. Write $t_{i,\alpha}$ for the Dynkin index divided by the adjoint index **including** the dimensions of the other tensor factors. Then
$$\sum_i t_{i,\alpha}x_i=1,\qquad \sum_i d_i c_i x_i=D.\tag{1}$$
The second equality follows by multiplying the first by the dimension of each simple algebra and summing. For singlets $c_i=0$.

Let $T_j=\operatorname{Tr}R^j$ on Weyl fermions. For $j=1,3$ one has $T_j=D-\sum_i d_i x_i^j$. By [the superconformal anomaly formulas](https://arxiv.org/pdf/2408.02953), Eq. (2.2), $32a=9T_3-3T_1$, $32c=9T_3-5T_1$. Since $c>0$, Theorem 1 reduces to
$$9T_3-17T_1=\sum_i d_i x_i(17-8c_i-9x_i^2)\ge0.\tag{2}$$
For $0\le x_i\le2/3$ each term is nonnegative as soon as $c_i\le13/8$. We prove the needed bound on multicharged matter, then handle the single-factor exceptions.

## 3. Representation estimates

For a nontrivial irreducible representation of just one simple algebra write $d$ for its dimension, $t$ for its index divided by the adjoint index, and $b=t\dim(\mathfrak g)/d$ for its Casimir ratio. Only $t<3$ can occur. The following short list of estimates is useful.

* $t\ge1/(2d)$.
* If $t<3/2$ then $b\le5/4$. If $t<1$ then $b\le9/8$. If $t<3/4$ then $b\le1$ except for the symmetric square of $SU(M)$ for $M\ge5$ or its dual. In that case $t=1/2+1/M$ and $b=1+1/M-2/M^2\le28/25$ (decreasing for $M\ge5$). If $t<1/3$ then $b\le13/16$.
* With $d\le8$ and $b>5/8$, the possibilities are the quartet of $SU(2)$, the adjoints of $SU(2),SU(3)$, the six of $SU(3)$ and its dual, and the five of $SO(5)$. For $d\le5$ and $t<3/4$ the only case above $1/2$ is the five of $SO(5)$.
* Under $t<3$ the only representations with $b>13/8$ are $\operatorname{Sym}^3$ of the defining $SU(M)$ for $2\le M\le5$ and the traceless symmetric tensor of $SO(5)$, including conjugates.

Here are details allowing these estimates to be checked directly. Start with [Gripaios and Nguyen](https://arxiv.org/pdf/2507.12348), Tables I–V. Their fermionic list has a looser index restriction, so use it as a superset. Retain only $T<3 T_{\rm adj}$ in their integer normalization. Up to conjugation and low-rank identifications the following are the rows. We include the cutoff ranks to make the finite checks explicit.

* For $SU(M)$ take the defining, adjoint, second symmetric and exterior powers. Their $(t,b)$ for the defining and two second powers are $(1/(2M),(M^2-1)/(2M^2))$ and $((M\pm2)/(2M),(M\mp1)(M\pm2)/M^2)$, with upper sign symmetric. For $\Lambda^j$, $t=\binom{M-2}{j-1}/(2M)$ and $b=j(M-j)(M+1)/(2M^2)$. Beyond the second power only $j=3,\ 6\le M\le16$ and $j=4,\ 8\le M\le10$ can contribute. For example $(M-2)(M-3)<12M$ is the third-power test. For $\operatorname{Sym}^3$, $t=(M+2)(M+3)/(4M)$ and $b=3(M-1)(M+3)/(2M^2)$, with $M=2,3,4,5$. The mixed $\omega_1+\omega_2$ row has $M=4,5,6$, $t=(M^2-3)/(2M)$ and $b=3(M^2-3)/(2M^2)$. The other retained rows are $\omega_1+\omega_3$ of $SU(5)$ with $(d,t)=(45,12/5)$, and $2\omega_2$ of $SU(4)$ with $(20,2)$. The adjoint has $(t,b)=(1,1)$ here and throughout.
* For $SO(M)$, $M\ge5$ with $SO(6)$ also covered by $SU(4)$, the vector has $(t,b)=(1/(M-2),(M-1)/(2(M-2)))$ and the traceless symmetric has $((M+2)/(M-2),M/(M-2))$. The spinor or half-spinor has $d=2^{\lfloor(M-1)/2\rfloor}$, $t=d/[8(M-2)]$ and $b=M(M-1)/[16(M-2)]$, through $M=18$ when the strict cutoff holds. Besides the adjoint and triality images, the extra rows are the vector-spinor of $SO(5),SO(7),SO(8)$ with $(d,t)=(16,2),(48,14/5),(56,5/2)$, and the three-form of $SO(7)$ with $(35,2)$. For instance the ordinary three-form for $M\ge9$ has $t=(M-3)/2\ge3$.
* For $Sp(2n)$ in the convention of defining dimension $2n$, $n\ge3$, the defining has $(t,b)=(1/(2n+2),(2n+1)/(4n+4))$, and the primitive second exterior power has $((n-1)/(n+1),n/(n+1))$. Beyond these and the adjoint, $\omega_3$ has $n=3,4,5$ and $\omega_4$ has $n=4$. The respective $(d,t)$ are $(14,5/8),(48,7/5),(110,9/4)$ and $(42,7/5)$.
* For the exceptional groups the nonadjoint entries are $(d,t)=(7,1/4),(27,9/4)$ for $G_2$, $(26,1/3)$ for $F_4$, $(27,1/4)$ for $E_6$ and $(56,1/3)$ for $E_7$.

Substitution in $b=t\dim(\mathfrak g)/d$ gives the estimates above. In the $SU(M)$ exterior-power rows it suffices to check the largest allowed $M$ for each $j\ge3$ and each cutoff, since $b$ increases with $M$ there.

## 4. The product-group step

Suppose one chiral multiplet transforms nontrivially under $k\ge2$ factors. Write $(d_j,t_j,b_j)$ for the single-factor data in increasing order of $d_j$. Strict one-loop asymptotic freedom gives
$$t_j\prod_{h\ne j}d_h<3,\qquad \prod_h d_h<6d_1^2.$$
Thus $d_1^{k-2}<6$. For $k\ge5$ this is impossible. For $k=4$ the only tuple is $(2,2,2,2)$, giving total $b$ equal to $3/2$. For $k=3$, $d_3<6d_1/d_2\le6$ and every $t_j<3/4$. All three ratios are at most $1/2$ except possibly for a five of $SO(5)$. In that case $d_1d_2<9$ from its index, both remaining factors cannot include another five, and actually $d_1=2$ since $3\cdot3=9$. So the sum is at most $3/8+1/2+2/3<13/8$.

For $k=2$, both indices are less than $3/2$. First suppose $b_j>1$ with $t_j<3/4$. By the exception in §3 we have $d_j=M(M+1)/2\ge15$ and $t_j>1/2$. The partner has dimension $<3/t_j<6$ and index $<3/d_j\le1/5$. Thus its ratio is at most $1/2$ by the small-dimension list, since the five of $SO(5)$ has index $1/3$. The sum is at most $28/25+1/2=81/50<13/8$. This covers the example raised in review, the 15 of $SU(5)$ times the four of $SU(4)$, with index products $4(7/10),15/8$ and ratio sum $28/25+15/32$.

In the remaining cases, if one $b_j>1$, its index is at least $3/4$, so the partner has dimension two or three. A three-dimensional adjoint partner would require the first dimension to be less than three, impossible. The doublet gives a sum at most $5/4+3/8=13/8$. A defining triplet requires $t_j<1$, giving at most $9/8+4/9<13/8$.

Otherwise both ratios are at most one. If one exceeds $13/16$, its index is at least $1/3$, so the other dimension is at most eight. To exceed $13/8$ the partner ratio must exceed $5/8$. The small-dimension list shows that this partner has index at least $1/3$ as well, so the first dimension is also at most eight. A representation of dimension at most eight, $13/16<b\le1$, must be an adjoint. Its partner must then have dimension two, contradicting $b_{\rm partner}>5/8$. This completes the multicharged case.

## 5. Single-factor exceptions and conclusion of Theorem 1

For $SU(M)$ with $M=3,4,5$ the cubic symmetric representation is impossible here. In units with fundamental index one, the total index budget is strictly below $6M$. The cubic symmetric consumes $15,21,28$ respectively, leaving at most $2,2,1$. Only defining or conjugate fields fit in that remainder, counting spectator dimensions. Their gauge anomalies cannot cancel the cubic symmetric anomaly $(M+3)(M+6)/2$ in fundamental units (Table I cited above). This removes these cases without any assumption about vectorlike matter.

The remaining exceptions have $(b,t)=(15/8,5/2)$ for the $SU(2)$ quartet and $(5/3,7/3)$ for the $SO(5)$ symmetric. By (1) and nonnegative $x_i$ each satisfies $x_i\le1/t$. In each case $8b+9/t^2<17$. Thus (2) is nonnegative term by term, proving Theorem 1.

## 6. Beyond the charge window for the record family

Theorem 2 needs a different estimate. Put $x=1-r_S\in[0,1/2]$ and $y_i=r_{q_i}-1\ge-2/3$. The index of $S$ in vector units is $N+2$. The one-loop and exact gauge conditions give
$$F\le 2N-8,\qquad \sum_i y_i=(N+2)x-(N-2).$$
To prove $a/c<5/4$ it suffices to prove $13T_1-9T_3<0$. The singlets contribute nonpositively. On $y\ge-2/3$ we have
$$13y-9y^3\le 9y+10/9,$$
since the maximum of $4y-9y^3$ on this interval is $16/(9\sqrt3)<10/9$. Consequently
$$13T_1-9T_3\le 2N(N-1)-\frac{(N-1)(N+2)}2(13x-9x^3)+9N((N+2)x-(N-2))+\frac{10}9N(2N-8).$$
This polynomial is convex in $x$. At zero it equals $N(-43N+64)/9$. At $1/2$ it equals
$$2N(N-1)-\frac{43}{16}(N-1)(N+2)+\frac92N(6-N)+\frac{10}9 N(2N-8).$$
The latter is negative at $N=5$ and has negative derivative there and negative quadratic coefficient. Both endpoints are therefore strictly negative for all $N\ge5$. This proves the second theorem, including flavor-breaking choices of vector charges.

The universal question remains open. In particular the proof of Theorem 1 uses the signs of all $x_i$ twice, in (2) and in limiting the exceptional charges. Theorem 2 replaces those signs in a particular family only.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003015/)

[Cho, Maruyoshi, Nardoni and Song](https://arxiv.org/pdf/2408.02953), Eq. (2.2) and §§3.7, 4.7 for the anomaly formula, record and question. [Gripaios and Nguyen](https://arxiv.org/pdf/2507.12348), Tables I–V, for the irreducible representation list with dimensions, indices and SU anomalies. The supersymmetric index cutoff and tensor-product inequalities below are imposed separately.
