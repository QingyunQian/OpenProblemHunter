# A subdivision specialization of Jackson–Procacci–Sokal and a finite half-plane audit

## Revised result

The general JPS theorem already covers the previous subdivision criterion, including length two at degree 19. Direct optimization also certifies degree 18 at length two. The separate finite contribution checks every connected simple graph on three through nine vertices against its own degree.

### Substitution in the earlier theorem

Use $v_e$ below and write $M_e=\max(1,|1+v_e|)$, $P=1+t$. In [Jackson, Procacci and Sokal, Theorem 1.2 and Eqs. 1.5–1.7d](https://arxiv.org/abs/0810.4703v3) one has $\Psi\le P^D$. For an edge xy incident at x the minimized weight is $|v_e|/M_e$. The product at y contributes $\sqrt{M_e}$ from that edge, so the summand is at most $|v_e| P^{(D-1)/2}$. Consequently $\widehat\Delta/|q|\le tP^{(D-1)/2}$. Using this estimate alone in (1.7d) gives $t(4P^{D-1/2}+3P^{(D-1)/2})$. For the original criterion we use only

$$
 |v_e|/(|q|\sqrt{M_e})\le 1/((D-1)^h-1).
$$

For the original small-t test the preceding coarse expression is already bounded by $7tP^{D-1}$ whenever $4\sqrt P+3P^{-(D-1)/2}\le7$. For $D\ge3$ and $1\le P\le8/7$ this follows from $4\sqrt P+3/P\le7$ by differentiation. Thus the old sufficient condition follows entirely from JPS. At D=19 and h=2, $t=1/17$ and the coarse expression is below 0.973.

### Strengthening the length-two comparison

Here all lengths are at least two, $D\ge18$, $z=q-1$, $R=|z|\ge D-1$, $t=1/(D-2)$, and $P=1+t$. Keep **the same** $z$ at every incidence. The former independent pointwise estimate for length two was insufficient. Put

$$
 s=|z-1|,\quad A=\max(1,R/s),\quad U=1+\frac1{(D-1)(D-2)},\quad B=\max(A,U).
$$

A length-two edge has $v=1/(z-1)$ and $M=A$. Every longer edge has $M\le1+(R+1)/(R^3-1)\le U$, since $(R+1)R(R-1)=R^3-R$. Thus $B\le P$ and $\Psi\le P^D$. By JPS (1.5) the scaled contribution per incidence is at most

$$
 \frac{|v|}{|q|M} B^{D/2}.
$$

This retains the whole product at the opposite vertex, including the edge itself. We bound **each** such expression times $D$ by $t P^{(D-2)/2}$, so mixed lengths require no homogeneity hypothesis.

* For length at least three use $DP^{D/2}/(R^3-1)$ and $D(D-1)\le (D-1)^3-1$.
* At length two with $A\le U$, use $D/|z^2-1|\le t$ and $U^{D/2}\le P^{(D-2)/2}$. Indeed $U^2\le P$ follows on putting $m=D-2$ from $m(m+1)^2-2m(m+1)-1=m^3-m-1>0$.
* At length two with $A>U$, use $B=R/s$ and $sM=R$. The bound times $D$ is

$$
 \frac{D(R/s)^{D/2}}{R\sqrt{2(R^2+1)-s^2}} .
$$

For $R-1\le s<R$ its logarithmic derivative in $s$ is $-D/(2s)+s/(2(R^2+1)-s^2)<0$, since $s^2<2(R^2+1)-s^2$. The maximum at $s=R-1$ is $D(R/(R-1))^{D/2}/(R(R+1))$, decreasing in $R$. At $R=D-1$ this is exactly $tP^{(D-2)/2}$.

Hence $\widehat\Delta/|q|\le tP^{(D-2)/2}$. Use Eq. 1.7b with $y=31/25$, giving the sufficient test

$$
 t P^{(D-2)/2}\,y < (1-P^{D/2}(y-1))\log y .
$$

The rational check below uses the positive first three terms of the atanh series for the logarithm at D=18. For monotonicity use the product rather than its individual factors. With $m=D-2$ the product $tP^{m/2}$ decreases because the logarithmic derivative is $-1/m+(\log(1+1/m)-1/(m+1))/2<0$. The derivative for $P^{(m+2)/2}$ is negative by $\log(1+1/m)<1/m$. This proves the extension through all $D\ge18$. It is a corollary of JPS. The elementary expansion below is an alternative derivation of the older weaker table. Its proof alone does not certify degree 18. The finite audit uses no subdivision assumption.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## 1. Arbitrary order

Take any loopless multigraph of maximum degree $D\ge3$, replacing its edges by internally disjoint paths of lengths at least $h$. Put

$$
t=\frac{D}{(D-1)^h-1}.
$$

If $t(1+t)^{D-1}\le 1/7$, the chromatic polynomial of the subdivision has **no zero even on or outside the circle** $|q-1|=D-1$. This includes the following minimum path lengths.

|Maximum degree|Sufficient minimum length|
|---|---:|
|3|5|
|4|4|
|5 through 23|3|
|24 and above|2|

Indeed $t$ and $(D-1)t$ are decreasing in $D\ge3$ at fixed $h\ge2$, since the reciprocal of the latter is $[(D-1)^h-1]/[D(D-1)]$, an increasing function by differentiation. At each initial degree the stronger inequality $t\exp((D-1)t)<1/7$ is checked with rational bounds in the script.

For a path of length $l$, the counts with two specified different endpoint colors and with two specified equal endpoint colors are respectively

$$
b_l=\frac{(q-1)^l-(-1)^l}{q},\qquad b_l+(-1)^l.
$$

Use the two eigenspaces of the all-ones matrix minus identity, then polynomial continuation. In the indicated region $q$ and all $b_l$ are nonzero. After removing the factors $b_l$ we have a Potts model on the original graph with edge weights $v_e=(-1)^l/b_l$. Setting $w=t/D$ gives

$$
|v_e/q|\le w,\qquad |v_e|\le t,
$$

using that $(R+1)/(R^h-1)$ decreases for $R=|q-1|\ge D-1$.

For a subset $U$ of original vertices, normalize the induced partition function by $q^{|U|}$ and denote it by $Z(U)$. Expansion over selected edges gives a sum over disjoint vertex sets $A$ of size at least two, with one factor per set

$$
z(A)=q^{1-|A|}\sum_{F\subseteq E(A),\ (A,F)\ {\rm connected}}\ \prod_{e\in F}v_e.
$$

Indeed the surviving equality constraints leave a free color per connected component. For $|A|=k+1$, overcount each connected set of edges by marking any one spanning tree. If $\tau(A)$ denotes the number of such trees in the induced multigraph, we obtain

$$
|z(A)|\le \tau(A)w^k(1+t)^{D(k+1)/2-k}\le\tau(A)[w(1+t)^{D-1}]^k.
$$

We prove inductively $|Z(U)/Z(U\setminus u)-1|\le 1/3$ for every $u\in U$, starting with the empty partition function one. Separate out the set containing $u$. The induction hypothesis bounds the quotient $|Z(U\setminus A)/Z(U\setminus u)|$ by $(3/2)^k$, deleting one other vertex at a time. It remains to bound the sum over all nontrivial trees rooted at $u$ with weight $x^k$, $x=3w(1+t)^{D-1}/2$.

Order the incident edges at each vertex and embed each rooted tree by the ordered edge choices along its paths into a tree with $D$ labeled child slots per node. The embedding determines the original tree even for parallel edges. Dropping collisions and all restrictions yields the depth recursion $F_0=1,\ F_{j+1}=(1+x F_j)^D$ including the trivial tree. It stays at most $4/3$, because $Dx\le3/14$ and $\exp(2/7)<4/3$. Subtract one, proving the induction. This proves nonvanishing. Every original degree is retained and the new degrees are two, so the claimed half-plane follows.

## 2. Every graph through nine vertices

For the 273191 connected simple classes on 3 through 9 vertices, every root satisfies $\operatorname{Re}q\le\Delta$. In fact all except cliques and cycles satisfy $\operatorname{Re}q\le\Delta-1/4$. For maximum degree at least three and excluding cliques only 20 cases required using the quarter-unit step instead of a half-unit step in this audit. Components multiply, graphs through two vertices are immediate, and parallel edges can be deleted down to one without affecting the polynomial or increasing degree. The weaker conjectured bound therefore holds for every loopless graph through order nine.

The same unrestricted bound holds for arbitrary clique sums of these examples and the subdivision family above. When two pieces meet in a clique and have no other cross edges the chromatic polynomial is their product divided by the falling factorial of the clique size. This follows by conditioning on the clique colors, and division cannot add a root. The maximum degree cannot decrease when retaining both pieces.

### Reproducible certificate

The graph generator incorporates the one from [our mixing-matrix audit](https://github.com/QingyunQian/OpenProblemHunter/tree/e4fb9b92a3a4e42e7855154715ee61eb0a01789e/problems/PC-090548-rational-mixing). Deleting a minimum-degree vertex proves coverage by induction. Disconnected intermediates are retained. Canonicalization orders refined degree and neighbor colors and minimizes the adjacency tuple over permutations in remaining classes, skipping permutations only of interchangeable twins.

Count partitions into $j$ independent sets to get the falling-factorial coefficients $a_j$. Choose the block containing the first remaining vertex and recurse on the complement. Each partition occurs once. For a trial boundary $h/k$, form the integer polynomial $k^n\chi(h/k+z)$ by nested multiplication and remove all powers of $z$, which correspond to allowed real boundary zeros. For the remainder apply the [Routh criterion](https://control.asu.edu/Classes/MAE318/318Lecture10.pdf). In descending order take alternate coefficients for the first two rows $u,v$. The next row uses $v_0 u_i-u_0 v_i$ for $i\ge1$ with zero padding, up to positive scaling by removing the gcd. Only strictly positive first columns certify success. Singular cases never count as successes. No roots are approximated.

Run with Python 3.12, standard library, assertions enabled.

```
python3 audit.py 9 >counts.txt
python3 crosscheck.py
```

The [counts](counts.txt) lines with numeric fields list order, degree, type, largest successful tested step $j$ for boundary $\Delta-j/4$ with $j$ from four down to zero, and multiplicity. The cross-check also compares 564 evaluations through six vertices with direct coloring counts and verifies the exponential estimates by rational Taylor bounds. These checks concern the stated sufficient conditions and finite range only.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
