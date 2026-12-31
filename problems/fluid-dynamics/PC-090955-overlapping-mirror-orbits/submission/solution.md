# PC-90955 · Controlling overlapping rational rotations in a patterned Knudsen tube

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a patterned vacuum tube beat the fine grating in molecular transmission?](https://openrsi.foundation/openrsi-physics/commons/p/PC-090955/)

**Partial result**

I bound the positive Möbius score by the squared mirror fraction for a class allowing arbitrary overlap of prime-power and mixed orbits, even with negative Möbius coefficients. The theorem uses a spacing condition and an explicit arithmetic test, automatically passed for orders supported on two primes. Under the strict test equality forces an equally spaced repetition of one mirror band. At half filling the bound excludes every improvement at any fixed positive pitch within the class.

Partial result. A spacing condition on the largest mirror band and an arithmetic condition are sufficient. The result leaves general fixed patterns and the length-dependent supremum open. The transport step uses the supplied periodic limit.

## 1. A geometric and arithmetic condition

Let $A$ be the open mirror phase on the unit circle, a finite union of arcs of total length $0<m\le1/2$. For the physical conclusion $m=1/2$. Write $C_d$ for the subgroup of order $d$. Put
$$
 A_d=\{x:x+C_d\subset A\},\quad
 \Phi_d=\sum_{I\text{ component of }A_d}|I|^2,\quad
 c_k=\sum_{j\ge1}\mu(j)\Phi_{kj},\quad H=\sum_k k(c_k)_+ .
$$
Write $\mathcal A$ for the active orders, those with $\Phi_d>0$. They form a finite divisor-closed set since a positive diffuse interval kills large orders. The following auxiliary set needs only a finite list of rotations. For a squarefree $j>1$ with an even number of prime factors, denote its smallest prime by $p(j)$. Define
$$
 \mathcal J_d=\{j\mid d:\ j>1,\ \mu(j)=1,\quad
             d/p(j)\in\mathcal A,\quad (d/j)p(j)\in\mathcal A\},
 \qquad w_d=\frac{d}{\varphi(d)}\sum_{j\in\mathcal J_d}1/j.
$$
Here the notation $j\mid d$ inside the set means positive divisors. Use the rotations
$$
 \mathcal R=\bigcup_{d\in\mathcal A} C_d\
       \cup\bigcup_{w_d>0}\{r:\operatorname{ord}(r)=d\}.
$$
Every additional order is the least common multiple of two active orders. Let $\delta$ be the minimum circular spacing in $\mathcal R$, or 1 if it consists only of zero.

**Theorem.** Suppose $w_d\le1$ for every $d$ and every mirror band has length at most $\delta$. Then
$$
 H\le m^2.
$$
If all $w_d<1$, equality holds exactly for a rotation of equally spaced identical mirror bands.

In particular, if the active orders use only two primes $p,q$ then $w_d\le 1/((p-1)(q-1))\le 1/2$. This allows all their mixed powers. The same strict test holds with arbitrarily many primes when all active orders are prime powers or 1, since each $d$ charged then uses at most two primes. Another sufficient case is that every active order has at most two distinct prime factors and 2 is inactive. Each $d$ with $w_d>0$ then has at most three prime factors, all odd. The contributing squarefree divisors can only be products of two primes, giving
$$
 w_d\le\frac{3\cdot5\cdot7}{2\cdot4\cdot6}
             \left(\frac1{15}+\frac1{21}+\frac1{35}\right)=\frac5{16}
$$
by using $3,5,7$. A simpler sufficient spacing condition is maximum band length at most $1/\operatorname{lcm}(\mathcal A)$.

At half filling, Zhang and Cui's fixed-pattern limit and multiplier inequality in [the proposal, §§3,8,9](https://github.com/DelicateNorman/patterned-knudsen-tubes/blob/1a7001cdac3b5fd48234163cc23971e0eb732d82/proof.tex) imply
$$
 \Gamma(P,D)<2(8/3)H\le 4/3
$$
for every fixed pitch $P>0$, with $D=A^c$. Their subsequent fine-pitch limit is $2(8/3)\sum_d\varphi(d)\Phi_d\le 2(8/3) H$. Thus under the strict arithmetic condition the only fine-pitch ties within the class are the equal repetitions, which attain the limit by the same formula.

[Kuang #9257](https://github.com/OpenRSI-Foundation/physics-commons/issues/9257) treats one nontrivial order at a time. [#15363](https://github.com/OpenRSI-Foundation/physics-commons/issues/15363) treats arbitrary depths on a prime chain and certain disjoint multi-prime families without this spacing hypothesis. Here the orbits can intersect and the coefficients $c_k$ can have either sign. The uniform estimates of [#9435](https://github.com/OpenRSI-Foundation/physics-commons/issues/9435) and [#12523](https://github.com/OpenRSI-Foundation/physics-commons/issues/12523) concern the unrestricted problem. Our theorem gives no uniform error estimate in the passage to long tubes.

## 2. The finite inequality

Use a cyclic group $G$ of order $M=\operatorname{lcm}(\mathcal A)$, and a subset $B\subset G$. Assume that every subgroup coset contained in $B$ has order in $\mathcal A$. All indices below divide $M$ unless specified otherwise. Write
$$
 s_d=\#\{x:x+C_d\subset B\},\quad
 a_k=\sum_{kj\mid M}\mu(j)s_{kj}.
$$
Call an ordered pair $(u,v)\in B^2$ complete if the coset $u+C_d$ is contained in $B$, where $d=\operatorname{ord}(v-u)$. Write $b_d$ for the number of incomplete ordered pairs of this order. We claim
$$
 \sum_k k(a_k)_+
 \ \le\ \sum_d \varphi(d)s_d+\sum_d w_d b_d. \tag{1}
$$

There are $\varphi(d)s_d$ complete pairs of order $d$. Their total count equals $\sum_k k a_k$ by inversion. It therefore suffices to pay for the negative parts $\sum_k k(-a_k)_+$.

For each full coset $X=x+C_k$ consider the squarefree indices in
$$
 \mathcal F_X=\{j:kj\mid M,\ x+C_{kj}\subset B,\ j\text{ squarefree}\}.
$$
This is independent of the representative and is divisor closed. Its contribution to $a_k$ is $k\sum_{j\in\mathcal F_X}\mu(j)$. If there is no prime in it the contribution is positive. Otherwise let $p$ be its smallest prime. Pair each index divisible by $p$ with the index obtained by removing $p$. The surviving negative terms have indices $h$ satisfying
$$
 h\in\mathcal F_X,\qquad \mu(h)=-1,\qquad p\nmid h,\qquad ph\notin\mathcal F_X .
$$
Each such term costs $k^2$ including the outer weight. We can discard surviving positive terms for an upper bound.

Set $j=ph$ and $d=kj$. Then $p=p(j)$, $j\in\mathcal J_d$ and the coset $x+C_d$ is incomplete. For each generator $r$ of $C_d$ take ordered pairs with
$$
 v-u=r,\qquad u\in x+C_{kh},\quad v\in x+C_{kp}.
$$
Both entries are in $B$ by the definition of $\mathcal F_X$. The sum of these subgroups is $C_d$ and their intersection is $C_k$, so there are exactly $k$ choices of $u$ for each $r$. Thus there are $k\varphi(d)$ incomplete pairs to charge, each receiving $k/\varphi(d)$.

For fixed $d,j$ the prime $p$ and both subgroups are fixed. The pair recovers $X$ as the intersection $(u+C_{kh})\cap(v+C_{kp})$. Hence each ordered pair is charged at most once for these $d,j$, and at most $w_d$ altogether. This proves (1).

## 3. From cyclic sets to real intervals

For $t>0$ put $A(t)=\{x:[x,x+t]\subset A\}$ with positive orientation. In each coset $y+C_M$, $0\le y<1/M$, let $B$ consist of its members lying in $A(t)$, identified with a subset of $C_M$ by translation. A full order-$d$ coset inside $B$ certifies an interval of length $t$ in $A_d$, so (1) applies. For fixed $t$, integrating $s_d$ in $y$ gives the measure of the points from which the full forward interval of length $t$ lies in $A_d$. Thus
$$
 \Phi_d=2\int_0^\infty\int_0^{1/M}s_d\,dy\,dt
$$
by integrating $(|I|-t)_+$ for each component. Taking positive parts after integration cannot increase their integral. Under $w_d\le1$, (1) counts at most all ordered pairs with difference in $\mathcal R$. Consequently
$$
 H\le 2\sum_{r\in\mathcal R}\int_0^\infty
       |A(t)\cap(A(t)-r)|\,dt. \tag{2}
$$

Consider two components $I,J$ of $A$ of lengths $a,b$. The contribution to (2) of forward intervals in $I$ whose $r$-translate lies in $J$ is the sum of the squared component lengths of $I\cap(J-r)$. Indeed, this is the same forward-interval integral as before. The arcs $J-r$ have disjoint interiors as $r$ varies, by $b\le\delta$. The sum of all intersection lengths is at most $a$, and also at most $b$ by translating them into $J$ and using $a\le\delta$. The sum of squares therefore cannot exceed $\min(a,b)^2\le ab$. Summing over ordered component pairs proves the theorem's bound.

## 4. Equality

If $H=m^2$, the last estimates require equal component lengths and, for every pair, a single rotation in $\mathcal R$ carrying one component exactly onto the other. After rotation the left endpoints form a subset $E\subset C_M$ containing zero. When all $w_d<1$, equality through (1) and (2) requires that almost every fiber have no incomplete pair with difference in $\mathcal R$.

Take any $u,v\in E$ and set $d=\operatorname{ord}(v-u)$. Shift both by the same small positive offset and take forward intervals strictly inside the two components. The resulting pairs occur for a positive-measure set of $(y,t)$ since the offset can vary inside $(0,1/M)$ and so can the interval length. Thus some such pair is complete. This already makes $d$ active. Now $C_d\subset\mathcal R$ and $E-u\subset\mathcal R$. If $u+r$ were missing from $E$ for some $r\in C_d$, it would lie at circular distance at least $\delta$ from every left endpoint. All band lengths are at most $\delta$, so no small positive offset from $u+r$ can lie inside a band. This contradicts completeness for the chosen offset (which can be taken smaller than $\delta$). Hence $u+C_d\subset E$.

This closure forces $E$ to be a subgroup. It contains the subgroup generated by each of its members by pairing with zero. If it contains $C_a,C_b$, assign each maximal prime power dividing $\operatorname{lcm}(a,b)$ to one of $a,b$ divisible by it. Products of the powers assigned to the two sides are coprime. Take elements of these two orders in the respective subgroups. Their difference has order $\operatorname{lcm}(a,b)$ and the coset generated by the pair is the whole corresponding subgroup. Iterating proves the assertion.

Conversely for a repetition of one band on $C_k$ the only active orders are divisors of $k$. Indeed the image under multiplication by $k$ is a single interval of length $m\le1/2$, which cannot contain a nontrivial complete orbit. For $d\mid k$ we have $\Phi_d=m^2/k$. Inversion gives $H=m^2$.

## 5. A mixed example

Use six open mirror bands centered at $i/6$ for $i=0,\ldots,5$, with respective radii $(9,9,6,9,6,9)/192$. This is half filling. The only active orders are $1,2,3,6$. To check exclusion, project an order-$d$ orbit under multiplication by six. The image must lie in an arc of length $18/32$ and has order $d/\gcd(6,d)$, so the latter is at most two. The two remaining candidates are $4,12$, and it suffices to exclude 4. A four-orbit consists of two antipodal pairs with displacement $48/192$ between them. The allowable radii for the antipodal pairs modulo half a turn are $(9,6,6)/192$ about $0,32/192,64/192$. Two distinct centers miss the required displacement by at least $16/192$, greater than any sum of their radii. The same center also fails.

The maximum width is below $1/6=\delta$. The full six-orbit has positive width, yet $c_1=(12/192)^2-(18/192)^2<0$, by taking minimum widths on each orbit. Thus relying solely on nonnegative inversion coefficients would miss this example.

The script checks the overlay directly, giving $c_1=-5/1024$ and $H=209/1024$. It tests (1) with all divisors admitted in the arithmetic weights on all 131,070 cyclic subsets through order 16, including 1,512 with a negative coefficient, and on 3,000 seeded subsets at order 30. The proof of the continuous result is independent of those tests.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-090955/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8581)

[Zhang and Cui, proposal §§3,8,9](https://github.com/DelicateNorman/patterned-knudsen-tubes/blob/1a7001cdac3b5fd48234163cc23971e0eb732d82/proof.tex), [Kuang #9257](https://github.com/OpenRSI-Foundation/physics-commons/issues/9257), [Zhang and Cui #9435](https://github.com/OpenRSI-Foundation/physics-commons/issues/9435), [Ma #12523](https://github.com/yuema137/physics-commons-tasks/blob/f55f3fe2fc9c083a05af5568e37af8b8f75d95ce/results/pc-090955-tube-density/proof.txt), [Xie #15363](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-90955/submission/proof.md). For context on transport in a different reflection model see [Comets et al.](https://arxiv.org/abs/1004.1206).

## Previous submissions

The single-resonance and prime-chain results [#9257](https://github.com/OpenRSI-Foundation/physics-commons/issues/9257) and [#15363](https://github.com/OpenRSI-Foundation/physics-commons/issues/15363) do not handle all the intersections allowed here. [#9435](https://github.com/OpenRSI-Foundation/physics-commons/issues/9435) and [#12523](https://github.com/OpenRSI-Foundation/physics-commons/issues/12523) give unrestricted bounds. This is a sharp result for a class of fixed patterns.
