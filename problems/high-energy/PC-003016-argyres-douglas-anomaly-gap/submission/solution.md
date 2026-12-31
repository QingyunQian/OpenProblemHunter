# PC-3016 · Two isolated anomaly pairs for Coulomb deformations of all type-A Argyres–Douglas pairs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Minimal central charges a and c of unitary interacting four-dimensional N=1 superconformal field theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-003016/)

**Partial result**

Under the inherited-anomaly and chiral-survival hypotheses for relevant homogeneous Coulomb superpotentials of type-A pairs, the following all-rank exclusion holds. The only anomaly data below the second pair in either coordinate are $(633/2000,683/2000)$ from $(A_1,A_4)$ at superpotential dimension $10/7$. The next pair is $(263/768,271/768)$ from the quadratic deformation of $(A_1,A_2)$. Every other admissible datum has both anomalies above $271/768$. The inequalities have no rank cutoff.

The input assumptions exclude extra mixing, accidental anomaly corrections and loss of the specified chiral through recombination. The statement classifies candidate anomaly data conditionally on an interacting infrared limit. It proves neither existence of the proposed endpoints nor a bound on arbitrary interacting N=1 theories.

## Conditional isolation theorem

Take integers $2\le p\le q$ and a positive-rank $(A_{p-1},A_{q-1})$ parent. Use a nonconstant homogeneous polynomial in Coulomb operators as an $\mathcal N=1$ superpotential, of UV dimension $d<3$. Homogeneity refers to the UV scaling dimensions, so sums and products of equal total weight are covered. There are no extra flipping fields. The following are the physical hypotheses on any endpoint under consideration.

* There is an interacting unitary endpoint without free sectors. The inherited symmetry $R=x r_2+2(1-x)I_3$, $x=1/d$, gives the exact anomalies without corrections. Here $r_2$ assigns $2\Delta$ to a Coulomb primary of dimension $\Delta$ and $I_3$ is the standard $SU(2)_R$ Cartan.
* For coprime $p,q$ the second scalar chiral in the decomposition of a smallest-dimension Coulomb multiplet survives as a nonzero chiral primary. For noncoprime $p,q$ a chiral moment map survives as a nonzero chiral primary. Equivalently for the proof it suffices to impose the strict inequalities on $x$ derived below.

Within these hypotheses the two smallest pairs of **candidate anomaly data**, ordered in either coordinate, are

$$\begin{array}{c|c|c|c}(p,q)&d&a&c\\\hline (2,5)&10/7&633/2000&683/2000\\ (2,3)&12/5&263/768&271/768\end{array}$$

Every remaining possibility has $c>a>271/768$. This is a gap above the two isolated possibilities. The word candidate matters because neither anomaly matching nor the unitarity of a selected chiral proves the existence of the infrared CFT. If only a subset of these flows exists, the exclusions still apply.

## The two inputs from the UV spectrum

Put $g=\gcd(p,q)$, $m=p+q$, $\mu=(p-1)(q-1)$. For the singularity $z_1^2+z_2^2+z_3^p+z_4^q$, the Jacobi basis $z_3^{i-1}z_4^{j-1}$ gives dimensions

$$\Delta_{ij}=1+\frac{pq-iq-jp}{m},\qquad 1\le i<p,\quad 1\le j<q.$$

Indeed the deformation weight is $1-(i-1)/p-(j-1)/q$ divided by $1/p+1/q$. Retain the entries above 1 for Coulomb coordinates. Reflection of both indices pairs dimensions around 1 and exactly $g-1$ entries have dimension 1. Thus the rank is $r=(\mu-g+1)/2$. Define

$$S=\sum_{i,j}(pq-iq-jp)_+,\qquad D=\sum_{\Delta>1}(2\Delta-1)=r+2S/m.$$

The standard hypersurface anomaly inputs are $4(2a_2-c_2)=D$ and $c_2=\mu pq/(12m)+r/6$. These follow from $R(A)=S/m$, $R(B)=\mu\Delta_{11}/4$ with $\Delta_{11}=pq/m$, and zero generic neutral hypermultiplets, using the topologically twisted measure formulas. Subscripts 2 refer to the parent.

An evaluation retaining the common-divisor correction gives

$$12S=\mu(2pq-m-1)-(g^2-1),\qquad L:=c_2-a_2=\frac{(g-1)m+\mu+g^2-1}{48m}.\tag{1}$$

For the first identity fix $k=p-i$. Summing $(kq-jp)_+$ over $j$ gives $q^2k^2/(2p)-kq/2+p f_k(1-f_k)/2$ where $f_k$ is the fractional part of $kq/p$. A term on the boundary is zero. The sum of $f_k(1-f_k)$ from $k=1$ to $p-1$ is $(p^2-g^2)/(6p)$, since including $k=0$ gives $g$ copies of the multiples of $g/p$ in $[0,1)$. Summing the polynomial part gives (1). The second formula follows from $8L=4c_2-D$.

## Endpoint map and the role of unitarity

The parent traces are $\operatorname{Tr}r_2=\operatorname{Tr}r_2^3=-48L$, $\operatorname{Tr}r_2 I_3^2=4a_2-2c_2=D/2$, with odd $I_3$ traces zero. Hence $\operatorname{Tr}R=-48Lx$ and $\operatorname{Tr}R^3=-48Lx^3+6Dx(1-x)^2$. Applying $a=3(3\operatorname{Tr}R^3-\operatorname{Tr}R)/32$ and $c=a-\operatorname{Tr}R/16$ gives

$$a=\frac{27}{16}D x(1-x)^2-\frac92 L x(3x^2-1),\qquad c=a+3Lx.\tag{2}$$

In particular $c>a$. Relevance implies $x>1/3$. On $1/3<x<1$, the first cubic factor in $a$ decreases and the second increases, so $a$ strictly decreases with $x$.

For $g=1$, the smallest dimension is $1+1/m$. Indeed there is an $i$ between 1 and $p-1$ with $iq\equiv-1\pmod p$, and $j=(pq-1-iq)/p$ then lies in the required range. The second scalar chiral has $(r_2,I_3)=(2\Delta_{\min}-2,1)$, hence $R=2+2x(\Delta_{\min}-2)$. For $g>1$ the chiral moment map has $(r_2,I_3)=(0,1)$ and $R=2(1-x)$. The respective survival hypotheses and strict $R>2/3$ therefore give

$$x<\frac{2m}{3(m-1)}\quad(g=1),\qquad x<2/3\quad(g>1).\tag{3}$$

Strictness excludes a surviving free scalar. This test is important because some apparently low values from (2) correspond to an operator below the unitarity bound, making an uncorrected interpretation unreliable.

## Coprime case

Here $L=r/(24m)$ and $D=r[4/3+(4r-3)/(3m)]$. If $r\ge4$ then $8\le m\le 2r+3$. The lower bound follows by maximizing $(p-1)(q-1)$ at fixed sum and the upper by $(p-2)(q-2)\ge0$. Thus $D/r\ge(4r+3)/(2r+3)\ge19/11$, $L/r\le1/192$ and $x<16/21$. At $y=16/21$, $3y^2-1>0$, so monotonicity gives

$$a/r\ge\frac{27}{16}\frac{19}{11}y(1-y)^2-\frac{9}{384}y(3y^2-1)>1/10.$$

This suffices at every such rank. The remaining pairs are obtained by factoring $2r=(p-1)(q-1)$.

* For $(2,7)$, $D=5$, $L=1/72$ and $x<3/4$. At $x=3/4$, (2) gives $a=93/256>271/768$.
* For $(3,4)$ the dimensions are $8/7,9/7,12/7$. The strict bound $d>9/7$ leaves $d\ge12/7$, including products. Thus $x\le7/12$, $D=37/7$, $L=1/56$, and (2) gives $a>1/2$.
* For $(2,5)$ the dimensions are $8/7,10/7$. The first is excluded by (3), and the second gives the first row of the table using $D=22/7$ and $L=1/84$. Every product has $x\le7/16$ and (2) gives $a>1/2$.
* For $(2,3)$ the only coordinate has dimension $6/5$. The linear deformation saturates the excluded bound in (3) and the only other relevant power is the square. With $D=7/5$, $L=1/120$, $x=5/12$, (2) gives the second row.

## Noncoprime case

By monotonicity and (3), $a>D/8-L$. For $r\ge3$ we have $m\ge8$, $g-1\le r$, $2r\le\mu\le3r$ and $g^2-1\le3\mu$. To see the divisor bounds, $\mu\ge(g-1)^2$ implies $r\ge(g-1)(g-2)/2$, which suffices for $g\ge4$. Smaller $g$ are immediate at this rank. Also $(g+1)/(g-1)\le3$. The sum bound follows by inspecting $p+q\le7$ with $g>1$. Finally $2pq/m\ge3$ since either both integers are at least 3 or $p=2$ and $q\ge6$.

By (1),

$$D\ge r+\frac{\mu}{6}\left(\frac{2pq}{m}-1-\frac4m\right)\ge\frac32r,\qquad L\le\frac{r+4\mu/m}{48}\le\frac{5r}{96}.$$

Consequently $a>13r/96\ge13/32$. At ranks one and two the noncoprime possibilities are $(2,4),(3,3),(2,6)$. For completeness, $p\ge4$ implies $2r\ge(p-1)(p-2)\ge6$, and $p=3$ requires $3\mid q$ with $r=q-2$. The pair $(2,6)$ has $D=7/2$, $L=1/24$ so $D/8-L>271/768$. For $(3,3)$ the unique dimension is $3/2$ and there is no relevant power with $d>3/2$. For $(2,4)$ the dimension is $4/3$, leaving its square. With $D=5/3$ and $x=3/8$ the first term of (2) already exceeds $271/768$ and the correction is positive. This exhausts the stated class.

The result separates an all-rank exclusion from a dynamical question. A lower-charge endpoint from these parents would need to evade an input, for instance by recombination of the tested chiral or additional mixing. No argument here excludes lower anomalies from other constructions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003016/)

- [PC-3016](https://openrsi.foundation/openrsi-physics/commons/p/PC-003016/) and [Cho et al.](https://arxiv.org/abs/2408.02953), especially the low-charge candidate and gauge realization.
- [Earlier submission #6107](https://github.com/OpenRSI-Foundation/physics-commons/issues/6107) for the anomaly map, numerical benchmarks and finite scan of linear $(A_1,A_{2k})$ deformations. The result here is an unbounded two-parameter proof with an explicit operator-survival condition and a gap.
- [Xie and Yan](https://arxiv.org/abs/2109.04090), especially the chiral dimensions and examples of decoupling. [Xie and Yonekura](https://arxiv.org/abs/1602.04817) for the quadratic minimal-rank deformation.
- [Xie and Zhao](https://arxiv.org/abs/1301.0210) and [Xie and Yau](https://arxiv.org/abs/1510.01324) for the UV anomaly and singularity formulas used below.

## Prior work on this problem

The earlier [#6107](https://github.com/OpenRSI-Foundation/physics-commons/issues/6107) reported finite scans and anomaly benchmarks and was not accepted. [Xie and Yan](https://arxiv.org/abs/2109.04090), in particular §3.4 and Table 1, already discuss the low-charge examples and the unitarity issue. The contribution here is a conditional all-rank isolation proof for the full two-index type-A family including noncoprime pairs, with a gap above the second datum. Neither the benchmark values nor the anomaly map are claimed as new.
