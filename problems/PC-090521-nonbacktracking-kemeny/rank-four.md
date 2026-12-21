# Rank four for every order

Use **edge count** $m=n+3$, starting at $m=8$. An entry $ij:t$ denotes a path of $t$ edges between branch vertices $i,j$, a loop meaning a cycle through that vertex. Omitted lengths are 1. Internal vertices are always fresh. Splitting an integer into $k$ balanced parts means lengths differing by at most one.

## Small cases

Each row gives a unique class. The value in this table is $K$ itself.

| $m$ | $K$ | length-labeled core |
|---:|---:|---|
|8|14089/960|01 02 03 12 13 23 23:2|
|9|1337/78|01 02 03 12 13 23 33:3|
|10|835/38|00:3 04 12 13 14 23 24 34|
|11|5210/209|00:4 04 12 13 14 23 24 34|
|12|1585/57|00:5 04 12 13 14 23 24 34|
|13|769/24|00:3 04 11:3 14 23 23:2 24 34|
|14|6893/196|00:3 03 11:4 13 23 23:2 23:2|
|15|401/10|00:3 03 11:3 13 22:3 23 33:3|

## Main table

Use $K=V/(2m)-1/2$ in the following rows.

| $m$ | all winners |
|---|---|
|16 through 34|A|
|35|B|
|36|A and B|
|37|B|
|38 through 524|C|
|525|D|
|526|C|
|527 and above|D|

**A.** Core `00:a 04 11:b 14 22:c 24 33:d 34`. Split $m-4$ into four balanced parts. With $j=m\bmod4$,
$$V_A=\tfrac{13}2m^2-14m-4-j(4-j)/2.$$

**B.** Core `00:a 02 11:b 13 22:3 23 33:3`. Split $m-9$ into two balanced parts.
$$V_B=\tfrac{13}2m^2-12m-\tfrac{149}2-\tfrac32((m-9)\bmod2).$$

**C.** Core `00:a 01 12 14 22:b 33:c 34 44:3`. Take $c$ from the floor and ceiling of $c_*=11m/27-3$, keeping $3\le c\le m-13$. Split $m-7-c$ into balanced $a,b$. Keep all choices giving the largest
$$V_C=\tfrac{533}{81}m^2-\tfrac{97}6m-\tfrac{61}2-\tfrac92(c-c_*)^2-\tfrac56((m-7-c)\bmod2).$$
There are two distinct classes precisely at $m\equiv\pm1\pmod{27}$ within the indicated C rows. The pair $a,b$ may be interchanged, while the attachment of $c$ is distinguished.

**D.** Core `00:a 01 12 13 22:b 34 35 44:c 55:d`. Split $m-5$ into two balanced sums $a+b,c+d$, then split each sum into two balanced parts. With $j=(m-5)\bmod4$,
$$V_D=\tfrac{79}{12}m^2-\tfrac{107}6m-\tfrac{27}4-\rho_j,\qquad
(\rho_0,\rho_1,\rho_2,\rho_3)=(0,19/12,5/3,19/12).$$
The two pairs and the two members of each pair can be interchanged. A, B and D each contribute a single class whenever listed.

## Exact certificate

This proof uses the finite checks in [validate4.py](validate4.py), with [output](check4.txt). All comparisons use integers and fractions. The following gives the enumeration, inequalities and tail argument needed to audit the calculation independently.

1. Enumerate sorted degree lists of length $v=1,\ldots,6$, minimum 3 and sum $2(v+3)$. This is exactly the recursion in [kernel.py](kernel.py) that chooses the next part up to the remaining average. At each vertex choose the loop count, distribute its remaining degree among later vertices up to their residual capacities, and recurse. Retain connected outputs, identifying permutations within equal degrees. This gives 1, 7, 20, 36, 30, 17 cores respectively. For $8\le m\le15$ enumerate all allowed positive lengths of sum $m$ on each core, sorted within parallel classes ([small.py](small.py)). The numbers tested are 2, 24, 137, 550, 1771, 4882, 11979 and 26833. Evaluate the [score quadratic](README.md) and identify ties under automorphisms. This gives the small table. Independent first-hitting checks on the representatives are in [direct.txt](direct.txt).

2. For each core find the maximizing vector $y$ on the sum-one simplex with zero lower bounds, via (1) of the proof. Let $S$ be its positive support. Solve the same equations on $S$ with true lower bounds outside $S$ and total zero, giving $b$. The resulting affine point $t=my+b$ has a common gradient coordinate $\mu=(Qt)_j$ on $S$. For every other coordinate $i$, $t_i=L_i$ and $\mu-(Qt)_i\ge0$ for every $m\ge16$, as checked by slope and value at 16. Thus, even if some free coordinate of $t$ is too small,
$$x^\top Qx\le t^\top Qt-2\sum_{i\notin S}(\mu-(Qt)_i)(x_i-L_i).$$
This is just (4) and expansion at $t$. The polynomial $t^\top Qt$ has coefficients $y^\top Qy,-2\sum_i L_i(y^\top Qy-(Qy)_i),b^\top Qb$. The middle coefficient follows from $\sum b_i=0$.

3. For 106 cores this polynomial is strictly below $13m^2/2-14m-6$, which A attains or exceeds. For the remaining outsider (index 102 in the zero-based generation order), the upper polynomial is $533m^2/81-56m/3-157/6$, strictly below the C polynomial before rounding minus 2. Each difference is checked positive at 16 with nonnegative derivative there and nonnegative leading coefficient. C loses less than 2 by taking a nearest integer and balancing the pair, since $9/8+5/6<2$. At 16 take $c=3$ and check directly. Thus only A–D remain.

4. For these four, indexed 93, 63, 90, 109, every inactive gradient gap exceeds 2 at 16 and is nondecreasing. The free positions are the variable loop lengths displayed above. Holding the other lengths fixed costs at most 2 in rounding the stationary value, as verified below, whereas increasing even one inactive length costs more than 4. D first becomes feasible at 17. On the free coordinates write $z=x-t$. The respective exact losses on their zero-sum subspace are
   * A, $2\sum z_i^2$.
   * B, $3(z_1-z_2)^2/2$.
   * C, $5(z_1-z_2)^2/6+9z_3^2/2$.
   * D, $5[(z_1-z_2)^2+(z_3-z_4)^2]/6+3(z_1+z_2-z_3-z_4)^2/4$.

   The code verifies the polynomial and affine coordinates, then these identities on all unit differences. This determines the forms by polarization in the basis of differences from the final coordinate. A and B give balancing immediately. For C any integer outside the two rounding choices costs at least $9/2$. For D a pair-sum difference of magnitude at least two costs at least three. So the two pair sums must be balanced, after which their individual balances give exactly the four residues shown above. These losses establish the rounding bounds and exhaust the equalities.

5. [phases.py](phases.py) implements the four values, and [validate4.py](validate4.py) checks every order from $m=16$ through 540, including all ties and their actual lengths. From 540 on, even the D polynomial minus 2 beats each other unrounded polynomial by the same derivative and leading-coefficient check. This proves the infinite tail. Different winning cores cannot become isomorphic upon subdivision by uniqueness of suppression. The stated swaps within each class follow from the displayed incidences.
