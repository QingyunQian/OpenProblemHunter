# PC-90586 | A finite criterion for linear attainment and infinite exclusions

We address the **separate linear question** for all prime powers $q$ and $`2\le k<\sigma`$. We give an if-and-only-if test with no unbounded length or entanglement variable. For each fixed $q,k$ it describes **all** yes instances in $\sigma$ by an effectively computable ultimately periodic set. The test is structural, potentially very large. Consequences requiring no such search include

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

The second inequality says $c\ge0$. Importantly, $`U>0`$ since $k\ge2$, and $`V-2W>0`$ even at $q=2$.

We will also use

$$
 A<h-Z\quad\Longrightarrow\quad C\ge m. \tag{2}
$$

In this case $`A+S>Z`$, so the unpivoted components on single sites must determine the logical message. For each single pivot choose the unique hull row with this pivot 1 and all other pivots 0. These rows span the residual hull after setting double pivots to zero. Its projection has rank at most one at **every** remaining site, since rank two there would extend the $2A$ double coordinates to $A+1$ independent pairs, then to a basis. Rotate the local axes symplectically so these projections lie on the first axis, using it as the single pivot. Orthogonality to the single rows now expresses all single second entries of pivot-cleared words through the $C$ outside second entries. This proves (2).

## 2. Consequences in closed form

Write $`L=V/(q-1)`$ and $`P=W/(q-1)`$. If $Z=uP+j$ with $u\ge1$ and $`0\le j<P`$, then

$$
 h\ge uL+2j,\qquad VZ-Wh\le j(V-2W).
$$

Indeed take $u$ copies of all projective points of dimension $m-1$ as generator columns. Each nonzero message has $uP$ zeros, so at $Z=uP$ this qualifies in the classical term of BWK ($`P\ge m-1`$). Apply the recursion $j$ times. Thus **every** residue with $`j(V-2W)<kU`$ is excluded, including $j=0$.

For binary $q$, $V-2W=1$ and $P=2U+1$. Thus $j\le2U$ excludes all residues when $k\ge3$. For $k=2$, $U=3$ and $h-Z\ge8$ in this range. If $`A<h-Z`$, (2) costs at least $4U$ in (1). Otherwise $C\ge k+A$ costs even more. Both exceed $j\le6$.

To finish binary $k=2,3$ below $P$, we use exact binary linear codes with verified minimum distances and, for the four small binary $k=3$ values $Z\in\{6,7,8,9\}$, exact MacWilliams linear-programming certificates.

* **Binary $k=2$ ($`m=4`$, $`4\le Z\le 6`$).** The extended Hamming code $`[8,4,4]_2`$ has length $8$, dimension $4$ and minimum distance $`d_{\mathrm{cl}}=4`$, so every nonzero codeword has at most $`Z_0=8-4=4`$ zeros (Singleton defect $`\delta=1`$). Applying the $+2$ recursion gives $`h\ge 8+2(Z-4)=2Z`$ for all $Z\ge 4$. On $4\le Z\le 6$ this yields slack $`VZ-Wh\le 15Z-7(2Z)=Z\le 6`$ and $h-Z\ge Z\ge 4$. If $`A<h-Z`$, (2) gives $C\ge 4$ and $UC\ge 12$; otherwise $A\ge 4$ gives $C\ge A+2\ge 6$ and $A+UC\ge 22$. Both contradict (1).
* **Binary $k=3$, $16\le Z\le 30$ ($`m=6`$).** The first-order Reed–Muller code $`\mathrm{RM}(1,5)=[32,6,16]_2`$ of affine functions on five bits has at most $`Z_0=16`$ zeros per nonzero codeword, so $`h\ge 32+2(Z-16)=2Z`$ and the slack is at most $`Z\le 30<kU=45`$.
* **Binary $k=3$, $10\le Z\le 15$ ($`m=6`$).** Shortening the extended binary Golay code $`[24,12,8]_2`$ six times yields a $`[18,6,8]_2`$ code (verified by full codeword enumeration in `verify.py`), giving $`Z_0=18-8=10`$ and $`h\ge 18+2(Z-10)=2Z-2`$ for all $Z\ge 10$. On $10\le Z\le 15$ the slack is at most $`63Z-31(2Z-2)=Z+62\le 77`$, while $h-Z\ge Z-2\ge 8$ forces either $C\ge 6$ (by (2), giving $`UC\ge 90`$) or $A\ge 8$ and $C\ge 11$ (giving $`A+UC\ge 173`$). Both exceed $77$.
* **Binary $k=3$, $Z\in\{6,7,8,9\}$ ($`\sigma\in\{4,5,6,7\}`$).** The even-weight code $`[7,6,2]_2`$ has $`Z_0=5`$ ($`\delta=0`$), so recursion gives $`h\ge 7+2(Z-5)=2Z-3`$. If $h\ge 2Z-2$, then $VZ-Wh\le Z+62\le 71$ while $h-Z\ge Z-2\ge 4$, forcing $`A+UC\ge\min(6U,\,4+7U)=90>71`$, impossible. Hence any attaining code must have $h=2Z-3\in\{9,11,13,15\}$ (which coincides with $`B_2(3,4..7)=(9,11,13,15)`$). At $h=2Z-3$, the slack is $VZ-Wh=Z+93\in\{99,100,101,102\}$ and $h-Z=Z-3\in\{3,4,5,6\}$. Since $`7U=105>102`$, (1) forces $C\le 6$. If $`A<h-Z`$ then (2) gives $C\ge 6$; if $A\ge h-Z\ge 3$ then $C\ge A+3\ge 6$ forces $A=3$ and $C=6$. Combined with $C\ge A+3$, **every** candidate has $C=6$ and $A\in\{0,1,2,3\}$, defining an $`[[n,3,d;c]]_2`$ linear EAQECC with $n=h-A+6$, $d=n-Z=Z+3-A$, and $c=3-A$.

  Let $`\mathcal C\subseteq\mathbb F_2^{2n}`$ be its check space, $`\mathcal C^{\perp_s}`$ its symplectic dual, and $`H=\mathcal C\cap\mathcal C^{\perp_s}`$ its hull of dimension $h$. Write $`A_w=W_H(w)`$ ($`A_0=1`$, $`\sum_{w=1}^n A_w=2^h-1`$) and $`D_w=W_{\mathcal C^{\perp_s}\setminus H}(w)`$ ($`D_w=0`$ for $`w<d`$, $`\sum_{w=d}^n D_w=2^{h+6}-2^h`$) for their symplectic weight distributions. By the quaternary symplectic MacWilliams identity over $`\mathbb F_2^{2n}`$ with Krawtchouk polynomials $`K_w(j;n,4)=\sum_{r=0}^{\min(w,j)}(-1)^r 3^{w-r}\binom jr\binom{n-j}{w-r}`$:
  1. $`H\subseteq\mathcal C=(\mathcal C^{\perp_s})^{\perp_s}`$ implies $`2^{h+6}A_w\le \sum_{j=0}^n K_w(j;n,4)(A_j+D_j)`$ for all $0\le w\le n$;
  2. $`\mathcal C\cup\mathcal C^{\perp_s}\subseteq\mathcal C+\mathcal C^{\perp_s}=H^{\perp_s}`$ with $`\mathcal C\cap\mathcal C^{\perp_s}=H`$ implies $`W_{\mathcal C}(w)+D_w\le W_{H^{\perp_s}}(w)`$, i.e. $`\sum_{j=0}^n K_w(j;n,4)(A_j+D_j)+2^{h+6}D_w\le 2^6\sum_{j=0}^n K_w(j;n,4)A_j`$ for all $0\le w\le n$.

  For every $A\in\{1,2,3\}$ and $Z\in\{6,7,8,9\}$, these linear inequalities are infeasible, witnessed by explicit positive integer Farkas dual certificates verified in exact integer arithmetic in `verify.py` (for $A=3$, i.e. $c=0$, the ordinary quantum Singleton bound $`n-k\ge 2(d-1)`$ also fails directly since $`h=2Z-3<2Z-2`$).

  When $A=0$, the hull $H$ has projection of dimension at most one on **every** site (a rank-two site would extend to $h$ independent hull coordinates with $`A\ge 1`$). Applying local symplectic rotations in $`\mathrm{Sp}(2,\mathbb F_2)`$ preserves all symplectic weights and places $`H=H_{\mathrm{bin}}\times\{0\}^n`$ for a binary linear $`[n,h]_2`$ code $`H_{\mathrm{bin}}=[I_S\mid L]`$ ($`S=h`$, $`C=6`$). Therefore $`A_w=W_{H_{\mathrm{bin}}}(w)`$ also satisfies binary MacWilliams nonnegativity,

  ```math
  2^h A^{\mathrm{bin}}_w=\sum_{j=0}^n K_w(j;n,2)\,A_j\ge 0 \qquad (0\le w\le n),
  ```

  where $`A^{\mathrm{bin}}_w=W_{H_{\mathrm{bin}}^\perp}(w)`$ is the weight distribution of the binary dual $`[n,6]_2`$ code $`H_{\mathrm{bin}}^\perp=\{(Lz_C,z_C):z_C\in\mathbb F_2^6\}`$. Moreover, since $`A=0<h-Z`$, the outside map $`E:\mathbb F_2^6\to\mathbb F_2^6`$ of Section 1 is injective, hence bijective: if $`E(v)=0`$ for $v\ne 0$ then the pivot-cleared representative $`((0,D(v)),(LE(v),E(v)))\in\mathcal C^{\perp_s}\setminus H`$ vanishes on all $S=h$ single sites, giving weight at most $`6<d`$, impossible. Consequently every nonzero $`z=(Lz_C,z_C)\in H_{\mathrm{bin}}^\perp\setminus\{0\}`$ has $`z_C\ne 0`$ ($`\operatorname{wt}_H(z_C)\ge 1`$) and lifts to $`u=((0,D(E^{-1}(z_C))),(Lz_C,z_C))\in\mathcal C^{\perp_s}\setminus H`$ of symplectic weight at most $`\operatorname{wt}_H(Lz_C)+6=\operatorname{wt}_H(z)+6-\operatorname{wt}_H(z_C)\le \operatorname{wt}_H(z)+5`$. Since $`\operatorname{wt}_s(u)\ge d`$, every nonzero codeword of $`H_{\mathrm{bin}}^\perp`$ has binary weight at least $d-5$, so $`A^{\mathrm{bin}}_w=0`$ for $1\le w\le d-6$ (in particular $`A^{\mathrm{bin}}_1=0`$ at $Z=6$, where $`d-5=4>1`$; at $Z\in\{7,8,9\}$, binary MacWilliams nonnegativity $`A^{\mathrm{bin}}_w\ge 0`$ alone already suffices). Together with (1)–(2) above, all four $A=0$ cases ($`Z\in\{6,7,8,9\}`$) are ruled out by explicit exact integer Farkas certificates verified in `verify.py`. Thus binary $k=3$ attains the bound for **no** $`\sigma>3`$.

## 3. An explicit yes/no criterion for all remaining triples

The following finite test, including its exact-distance equality, characterizes the answer without assuming any classical code tables.

First compute $h$. For $k\le s\le\sigma$ use one nonnegative integer per projective point in dimension $m-1$. Require the positive support to span, and for each nonzero linear functional require that the total multiplicity in its kernel be at most $k+s-1$. The maximum total is $`N_q(m,s-k)`$ by the generator matrix characterization. Zero columns can be replaced by nonzero columns, preserving rank and only reducing zero counts. Each total is bounded by $`V(k+s-1)/W`$ by counting incidences. Take the maximum of $2\sigma$ and all these optima plus $`2(\sigma-s)`$.

Loop over nonnegative $A,C$ satisfying (1), (2), $S=h-2A\ge0$ and $`h-A+C>Z`$. For each pair do the following over $`\mathbb F_q`$, with site pairing $x z'-z x'$.

1. On $`y=(a,v)\in\mathbb F_q^{2A}\oplus\mathbb F_q^m`$ enumerate two linear maps $D,E$ to $`\mathbb F_q^C`$ such that the pullback of the outside form by $`(D,E)`$ is $`-J_A\oplus J_k`$, where $`J_i`$ is the standard symplectic form on $i$ pairs.
2. Choose a subset $`T\subseteq\mathbb F_q^C`$ and positive multiplicities $`b_l`$ for $l\in T$ summing to $S$ (allow the empty support). For every $a$, $v\ne0$ and every tuple $`(t_l)_{l\in T}`$ of field elements compute

$$
 F=\#\{i:a_i^{\rm pair}=0\}
 +\sum_{l\in T:\ l\cdot E(y)=0}(b_l-{\bf1}_{t_l\ne0})
 +\#\{j:E_j(y)=0,\ D_j(y)+\sum_l l_j t_l=0\}.
$$

**Answer yes iff one choice has $\max F=Z$.** The maximum runs over the variables in step 2 after fixing support and multiplicities.

To prove necessity, keep the pivot axes of Section 1. Use the pivot entries themselves as variables, namely $a$ on double sites and scalars $`r_i`$ on single sites, along with symplectic logical coordinates $v$. Each single hull row has outside first column vector $`l_i`$ and zero outside second vector. The outside pairs are therefore $`(D(y)+\sum_i l_i r_i,E(y))`$. Orthogonality forces the single sites to be $`(r_i,-l_i\cdot E(y))`$, even for double hull inputs. At $r=0$ they contribute no symplectic pairing. The double sites contribute $`J_A`$, giving exactly the condition of step 1. Group the equal $`l_i`$ and set $`t_l`$ to the sum of their $`r_i`$. For a group with second component zero, a prescribed nonzero sum sacrifices exactly one zero site at optimum. If the second component is nonzero, no zero is possible and the sum is free. This proves the formula for the maximum.

Conversely realize those displayed site pairs for independent coordinates $`(a,r,v)`$. The terms involving $r$ cancel between the single and outside pairings. The pullback is precisely $`J_k`$ on $v$ with all other variables radical. The map is injective since $a,r$ occur as pivot entries and $v$ has nondegenerate pairing. Its image defines the required code by Section 1, with maximum zero count $Z$ on logical words exactly as tested. This proves sufficiency.

## 4. One calculation for all defects at fixed alphabet and dimension

For $Z\ge P$ the slack in (1) is at most $`(P-1)(V-2W)`$. For smaller $Z$ use $VP$. Thus the number of maps and supports to consider has a bound independent of $\sigma$. For fixed maps and support each test $F\le Z$ or $F=Z$ is linear in multiplicities and $Z$. Take a finite conjunction of the inequalities and a disjunction of the equalities. The classical step is likewise a formula of integer addition and order, by a finite disjunction over spanning supports and quantification over $s$ and multiplicities. An optimum is expressed by feasibility and absence of a larger feasible value, including the $2\sigma$ option. This yields a single Presburger formula in $\sigma$.

For clarity, elimination here is effective. Use disjunctive normal form and eliminate one existential variable per step (universals by complement). In a conjunction of inequalities and congruences, scale the variable by the common multiple of its nonzero absolute coefficients, scaling each corresponding constraint and modulus to give coefficient $\pm1$ and imposing divisibility on the new variable. Split negated congruences into residues. With common modulus $M$, test the $M$ successive integers starting at a greatest lower bound, branching on which lower bound is greatest. If there is no lower bound, any feasible residue can be sent arbitrarily far down. This removes the variable. A single free integer then has only finitely many inequality endpoints and periodic congruences. This gives an algorithm for the entire eventually periodic answer, with no efficiency claim.

## Checks

Run `python3 -I -B verify.py` for exact codeword-distance verifications (`[8,4,4]_2`, `[7,6,2]_2`, `[18,6,8]_2`, `[32,6,16]_2`), the analytic exclusions, and exact integer Farkas dual verification of all 16 binary $k=3$ MacWilliams LP cases at $Z\in\{6,7,8,9\}$, and `python3 -I -B audit.py` for small direct comparisons of the compressed maximum against the full symplectic model. The latter tests the representation, not an exhaustive enumeration of all triples.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
