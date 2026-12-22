# PC-90586 | A finite criterion for linear attainment and infinite exclusions

We address the **separate linear question** for all prime powers $q$ and $2\le k<\sigma$. We give an if-and-only-if test with no unbounded length or entanglement variable. For each fixed $q,k$ it describes **all** yes instances in $\sigma$ by an effectively computable ultimately periodic set. The test is structural, potentially very large. Consequences requiring no such search include

* For binary $k=2,3$ the answer is **never**.
* For every binary $k\ge2$ it is **never** once $k+\sigma-1\ge 2^{2k-1}-1$.
* For every $q,k$ there are explicit infinite progressions of no instances (Section 2).

We leave the arbitrary-channel minimum open. We use the linear symplectic model and Theorem 5 of [Baek, Won and Kim](https://arxiv.org/pdf/2611.32126) (BWK), in particular their observation that logical words can be adjusted on a hull information set. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3875) and [review comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/3875#issuecomment-7913944245) discuss the excluded binary boundary. Our argument counts **also the zero coordinates outside** a pivot set, then compresses the single pivots by their residual maps.

## 1. A length bound

Use the following integers throughout.

$$
 m=2k,\quad Z=k+\sigma-1=n-d,\quad
 V=q^m-1,\quad W=q^{m-1}-1,\quad U=q^{m-2}-1,\qquad h=B_q(k,\sigma).
$$

In an attaining code the symplectic dual of the check space has radical (hull) of dimension $h=n-k-c$ and nondegenerate logical quotient of dimension $m$. Conversely such a subspace defines the linear EA code by taking its symplectic orthogonal as check space. Its check rank is $2n-h-m$ with radical dimension $h$, so the number of pairs is $n-h-k$. Distance is the minimum site weight outside the radical in the dual.

Choose $h$ independent scalar hull coordinates, maximizing the number $A$ of sites contributing both coordinates. Let $S=h-2A$ sites contribute one each and $C=n-A-S$ contribute neither. Set the pivot entries to zero by adding a unique hull element to each logical representative. This gives a linear map on the $m$ logical variables. Across its $V$ nonzero messages, a double pivot is zero $V$ times, a single pivot at least $W$ times and each other site at least $U$ times, by rank-nullity. Every such word has at most $Z$ zero sites, whence

$$
 \boxed{(V-2W)A+UC\le VZ-Wh,\qquad
 C\ge A+k,\qquad n=h-A+C.} \tag{1}
$$

The second inequality says $c\ge0$. Importantly, $U>0$ since $k\ge2$, and $V-2W>0$ even at $q=2$.

We will also use

$$
 A<h-Z\quad\Longrightarrow\quad C\ge m. \tag{2}
$$

In this case $A+S>Z$, so the unpivoted components on single sites must determine the logical message. For each single pivot choose the unique hull row with this pivot 1 and all other pivots 0. These rows span the residual hull after setting double pivots to zero. Its projection has rank at most one at **every** remaining site, since rank two there would extend the $2A$ double coordinates to $A+1$ independent pairs, then to a basis. Rotate the local axes symplectically so these projections lie on the first axis, using it as the single pivot. Orthogonality to the single rows now expresses all single second entries of pivot-cleared words through the $C$ outside second entries. This proves (2).

## 2. Consequences in closed form

Write $L=V/(q-1)$ and $P=W/(q-1)$. If $Z=uP+j$ with $u\ge1$ and $0\le j<P$, then

$$
 h\ge uL+2j,\qquad VZ-Wh\le j(V-2W).
$$

Indeed take $u$ copies of all projective points of dimension $m-1$ as generator columns. Each nonzero message has $uP$ zeros, so at $Z=uP$ this qualifies in the classical term of BWK ($P\ge m-1$). Apply the recursion $j$ times. Thus **every** residue with $j(V-2W)<kU$ is excluded, including $j=0$.

For binary $q$, $V-2W=1$ and $P=2U+1$. Thus $j\le2U$ excludes all residues when $k\ge3$. For $k=2$, $U=3$ and $h-Z\ge8$ in this range. If $A<h-Z$, (2) costs at least $4U$ in (1). Otherwise $C\ge k+A$ costs even more. Both exceed $j\le6$.

To finish binary $k=2,3$ below $P$, start at $Z=m$, defect one. A four-row parity check with $m+4$ distinct nonzero columns containing a basis gives dimension $m$ and distance at least three. Therefore $h\ge 2Z-m+4$ by recursion. For $k=2$ this gives slack $VZ-Wh\le Z\le6$ and $h-Z\ge4$. Again (2) or $C\ge k+A$ gives $C\ge4$. For $k=3$ and $6\le Z\le15$ the slack is at most $Z+62\le77$, while $h-Z\ge4$ forces $C\ge6$ and $UC\ge90$. Finally for $16\le Z\le30$ use the binary length-32 dimension-six code of affine functions on five bits, with at most 16 zeros on a nonzero word. Thus $h\ge2Z$ and the slack is at most 30, less than $kU=45$.

## 3. An explicit yes/no criterion for all remaining triples

The following finite test, including its exact-distance equality, characterizes the answer without assuming any classical code tables.

First compute $h$. For $k\le s\le\sigma$ use one nonnegative integer per projective point in dimension $m-1$. Require the positive support to span, and for each nonzero linear functional require that the total multiplicity in its kernel be at most $k+s-1$. The maximum total is $N_q(m,s-k)$ by the generator matrix characterization. Zero columns can be replaced by nonzero columns, preserving rank and only reducing zero counts. Each total is bounded by $V(k+s-1)/W$ by counting incidences. Take the maximum of $2\sigma$ and all these optima plus $2(\sigma-s)$.

Loop over nonnegative $A,C$ satisfying (1), (2), $S=h-2A\ge0$ and $h-A+C>Z$. For each pair do the following over $\mathbb F_q$, with site pairing $x z'-z x'$.

1. On $y=(a,v)\in\mathbb F_q^{2A}\oplus\mathbb F_q^m$ enumerate two linear maps $D,E$ to $\mathbb F_q^C$ such that the pullback of the outside form by $(D,E)$ is $-J_A\oplus J_k$, where $J_i$ is the standard symplectic form on $i$ pairs.
2. Choose a subset $T\subseteq\mathbb F_q^C$ and positive multiplicities $b_l$ for $l\in T$ summing to $S$ (allow the empty support). For every $a$, $v\ne0$ and every tuple $(t_l)_{l\in T}$ of field elements compute

$$
 F=\#\{i:a_i^{\rm pair}=0\}
 +\sum_{l\in T:\ l\cdot E(y)=0}(b_l-{\bf1}_{t_l\ne0})
 +\#\{j:E_j(y)=0,\ D_j(y)+\sum_l l_j t_l=0\}.
$$

**Answer yes iff one choice has $\max F=Z$.** The maximum runs over the variables in step 2 after fixing support and multiplicities.

To prove necessity, keep the pivot axes of Section 1. Use the pivot entries themselves as variables, namely $a$ on double sites and scalars $r_i$ on single sites, along with symplectic logical coordinates $v$. Each single hull row has outside first column vector $l_i$ and zero outside second vector. The outside pairs are therefore $(D(y)+\sum_i l_i r_i,E(y))$. Orthogonality forces the single sites to be $(r_i,-l_i\cdot E(y))$, even for double hull inputs. At $r=0$ they contribute no symplectic pairing. The double sites contribute $J_A$, giving exactly the condition of step 1. Group the equal $l_i$ and set $t_l$ to the sum of their $r_i$. For a group with second component zero, a prescribed nonzero sum sacrifices exactly one zero site at optimum. If the second component is nonzero, no zero is possible and the sum is free. This proves the formula for the maximum.

Conversely realize those displayed site pairs for independent coordinates $(a,r,v)$. The terms involving $r$ cancel between the single and outside pairings. The pullback is precisely $J_k$ on $v$ with all other variables radical. The map is injective since $a,r$ occur as pivot entries and $v$ has nondegenerate pairing. Its image defines the required code by Section 1, with maximum zero count $Z$ on logical words exactly as tested. This proves sufficiency.

## 4. One calculation for all defects at fixed alphabet and dimension

For $Z\ge P$ the slack in (1) is at most $(P-1)(V-2W)$. For smaller $Z$ use $VP$. Thus the number of maps and supports to consider has a bound independent of $\sigma$. For fixed maps and support each test $F\le Z$ or $F=Z$ is linear in multiplicities and $Z$. Take a finite conjunction of the inequalities and a disjunction of the equalities. The classical step is likewise a formula of integer addition and order, by a finite disjunction over spanning supports and quantification over $s$ and multiplicities. An optimum is expressed by feasibility and absence of a larger feasible value, including the $2\sigma$ option. This yields a single Presburger formula in $\sigma$.

For clarity, elimination here is effective. Use disjunctive normal form and eliminate one existential variable per step (universals by complement). In a conjunction of inequalities and congruences, scale the variable by the common multiple of its nonzero absolute coefficients, scaling each corresponding constraint and modulus to give coefficient $\pm1$ and imposing divisibility on the new variable. Split negated congruences into residues. With common modulus $M$, test the $M$ successive integers starting at a greatest lower bound, branching on which lower bound is greatest. If there is no lower bound, any feasible residue can be sent arbitrarily far down. This removes the variable. A single free integer then has only finitely many inequality endpoints and periodic congruences. This gives an algorithm for the entire eventually periodic answer, with no efficiency claim.

## Checks

Run `python3 -I -B verify.py` for the analytic exclusions and `python3 -I -B audit.py` for small direct comparisons of the compressed maximum against the full symplectic model. The latter tests the representation, not an exhaustive enumeration of all triples.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
