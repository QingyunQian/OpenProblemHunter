# A three-dimensional layout theorem and a global-qubit decoding threshold for Brell codes

Parts (i) and (ii) completely. For (iii) a finite-order selection rule and an exponentially small bound at small total perturbation norm. Stability at fixed local strength remains open.

A multiscale random displacement and local lemma give a bounded-density bounded-range layout exactly for carpet product dimension below three. A syndrome-only polynomial decoder protects the extended qubit with stretched exponential suppression under local stochastic Pauli noise. It need not recover any puncture qubits.

## 1. A subcritical layout lemma

Use sup norms. Let a finite set $`X`$ of sites with bounded multiplicities in a fixed integer grid of dimension $`m`$ satisfy

```math
|B_X(x,t)|\le C t^D\quad(t\ge1),\qquad D<d,
```

with ambient balls. Then there is a placement in $`\mathbb R^d`$ with a uniform bound on unit-cube load, and any originally bounded-range interactions remain bounded-range. Constants depend on the growth data and dimensions only. We prove the strict inequality case, with no claim of a small distortion inverse.

Fix $`D<a<d`$. Start with a sufficiently large dyadic $`r_0`$ and put $`r_{i+1}=r_i^2`$. At a top level $`R`$ with $`R^a\ge|X|`$, map everything to zero. Maintain load at most $`R^a`$ in each grid cube of side $`R`$. Descend one step to $`r=\sqrt R`$. The current placement $`F`$ is fixed during this step.

For every dyadic $`s`$ between $`r`$ and $`R`$ use the tensor tent partition of unity on $`s\mathbb Z^m`$. At $`x`$ at most $`2^m`$ weights are positive, some weight is at least $`2^{-m}`$, all participating centers are within $`s`$, and the sum of absolute weight changes is at most $`C_m|x-y|/s`$ by multilinear interpolation. Give each center an independent random vector uniform on $`[-\delta s,\delta s]^d`$, $`\delta=r^{-\epsilon}`$, with fresh variables across scales. Add the interpolants over these scales to $`F`$ to obtain $`F'`$. Displacements have size at most $`2\delta R`$, and Lipschitz cost at most $`C_m\delta(1+\log R)`$. These costs sum to a constant over all descending steps, even for arbitrarily high starting levels. Choose $`r_0`$ large enough to keep their sum below one.

### Load moment

Fix a target cube of side $`r`$. Only a deterministic list of at most $`C_d R^a`$ sites can enter it, by the previous load bound and maximum displacement. For a tuple of distinct sites, expose the event of all hitting this cube in tuple order. For a new site at distance $`\ell`$ from its nearest predecessor, if $`\ell\ge4r`$ take a dyadic $`s`$ comparable to $`\min(\ell,R)`$ with $`2s<\ell`$. The large-weight center at this site is absent from all earlier evaluations. Conditioning on all variables except its vector bounds the conditional hit probability by

```math
\min\{1,C_{m,d}[r/(\delta\min(\ell,R))]^d\}.
```

Use 1 for closer sites and the scale $`R`$ for the first. This is a bound given the earlier hit events, since they do not use the selected vector. It also follows by integrating out the last site's vector first in a fixed tuple.

For tuple length at most a fixed integer $`k`$, sum these bounds over new sites. Within distance $`R`$ of predecessors use dyadic shells and the original growth bound around each predecessor. Shells up to $`r/\delta`$ cost $`O_k((r/\delta)^D)`$ and the remaining geometric sum has the same bound since $`D<d`$. For more distant sites and the first site use the candidate list. The total is bounded by

```math
C_k\left[r^{D(1+\epsilon)}+r^{2a-d+d\epsilon}\right]\le C'_k r^{a-\eta}
```

for some $`\eta>0`$ by choosing $`\epsilon>0`$ small. The constants are independent of the current placement. Thus the $`k`$th falling factorial moment of load is at most $`(C'_k r^{a-\eta})^k`$. For $`r^a>2k`$, overload probability is at most $`(2C'_k)^k r^{-k\eta}`$.

### Making the estimate simultaneous

Use one bad event per reachable grid cube. Events sharing a variable have candidate sites at original distance at most $`2R`$, so by the uniform Lipschitz bound their target cubes are within $`O(R)`$ of each other. Hence the dependency degree is at most $`C(R/r)^d=C r^d`$. Choose $`k\eta>d+1`$ and then $`r_0`$ sufficiently large. The symmetric Lovász local lemma gives a realization avoiding every overload. This is a finite dependency graph at every step. Fix such a realization and repeat. At the bottom all unit cubes have bounded load. Ties can be separated by bounded displacements, or assign each bottom cube its own enlarged box with enough distinct unit grid positions, costing a constant range factor. This proves the lemma.

## 2. Applying the lemma to the unchanged stabilizers

Let $`T`$ be the connected carpet complex with vertices $`V`$, edges and retained square faces. Its dual here is the reversed transposed chain complex, so no large check is introduced around a removed square. Put $`L=b^\ell`$, $`M=b^2-c^2`$, $`D=2\log_b M`$. Physical sites are product cells in middle degree of $`T\otimes T^*`$, with positions given by the two original cell centers (double coordinates to make them integral). Stabilizer incidence is bounded range. A ball of radius $`t`$ meets a bounded number of aligned blocks of side $`b^j\in[t,bt]`$ in either factor, each containing at most a constant times $`M^j`$ cells including shared boundaries. Thus the lemma applies with exponent $`D`$ precisely in the subcritical regime. For example $`(b,c)=(16,14)`$ has $`M=60<64`$.

For completeness the opposite strict inequality is impossible. The carpet edge graph has diameter $`O_b(L)`$: reach a corner of a unit cell and go from each subblock corner to a parent corner along the connected retained block boundaries, at cost $`O_b(b^j)`$ for a parent of side $`b^j`$. Sum the geometric series. Product vertex pairs are physical sites. Neighboring pairs differing by one edge in either coordinate share a check, and edge-pair and face-pair sites are within a bounded number of check steps of vertex pairs by incidence. Thus a bounded-range layout has diameter $`O_b(L)`$ but at least a constant times $`L^D`$ sites. Bounded density excludes $`D>3`$. Equality for integer carpet data with $`b>1`$ would require $`M^2=b^3`$, hence $`b=u^2`$, $`M=u^3`$ and $`c^2=u^2 u(u-1)`$. The consecutive positive integers $`u,u-1`$ cannot both be squares. This completes (i).

## 3. Which errors matter

Write $`\mathbf1=\sum_{v\in V}v^*`$. In the vertex-pair block use

```math
\bar Z_v=v\otimes\mathbf1,\qquad \bar X_w=\mathbf1\otimes w
```

in chain and dual notation respectively, zero elsewhere. These are closed because the all-ones cochain annihilates every edge boundary. Changing $`v`$ by a path boundary changes $`\bar Z`$ by a product boundary, and likewise for $`w`$ and $`\bar X`$. They intersect once. This is exactly the $`H_0(T)\otimes H^0(T)`$ global factor. Each Pauli type has $`|V|`$ disjoint representatives. A zero-syndrome Pauli acting on that factor must meet all representatives of at least one type. The protected distance is therefore exactly $`|V|`$, attained by a slice. Moreover **any** zero-syndrome Pauli supported in a box of diameter smaller than the carpet span acts trivially on the global qubit, since both detecting slices can be chosen outside. Multiplication of such neutral operators is harmless even if each changes other logical factors.

## 4. Syndrome-only algorithm

Use the original four-dimensional cell coordinates as classical labels. Rescale by a constant so each check and its sites are within distance one. Work over binary Pauli vectors and use the full syndrome matrix. Fix $`Q=100`$, $`r_j=Q^j`$. At scale $`j`$:

1. Connect remaining defects at distances at most $`7r_j`$ and find connected components.
2. For each component of diameter at most $`7r_j`$, choose one defect as anchor. Solve by elimination for a Pauli in the radius $`12r_j`$ ball of the anchor whose syndrome equals exactly this component and vanishes everywhere else. Apply it on success, otherwise defer.
3. Continue on remaining defects to a scale exceeding system diameter and use unrestricted elimination if necessary.

There are logarithmically many scales and polynomial work. Supports may overlap. The specified syndrome means no new defects are generated.

### Correctness for sparse chunks

A zero-chunk is an erroneous site. A $`j`$-chunk is a union of two disjoint $`(j-1)`$-chunks of diameter at most $`r_j`$ for the union. Let $`E_j`$ be the union of all $`j`$-chunks, nested decreasing. For $`x\in E_j\setminus E_{j+1}`$ no $`y\in E_j`$ can have distance in $`(2r_j,(Q-2)r_j]`$: chunks containing them would be disjoint and together a $`(j+1)`$-chunk. Consequently $`E_j\cap B(x,2r_j)`$ has diameter at most $`4r_j`$ and distance greater than $`(Q-4)r_j`$ from the rest of $`E_j`$. Two such groups coincide or are disjoint by the same gap.

Partition actual errors by taking these groups in increasing $`j`$, omitting previously assigned sites. Ungrouped sites at step $`j`$ belong to $`E_j`$. Every level-$`j`$ group is separated from groups at this or higher levels by more than $`(Q-4)r_j`$. This partition is only for analysis.

Inductively, at stage $`j`$ all lower groups have been cleared of syndrome. Components at this stage cannot mix still active groups because defects remain a subset of the original defects within one of their source sites' unit neighborhoods. All remaining defects from a level-$`j`$ group fit into a single component of diameter at most $`4r_j+2`$. Its original Pauli times all earlier corrections for that group witnesses solvability: earlier anchors are within one of the group sites by distance one, and earlier correction radii are at most $`12r_j/Q`$. The entire witness is within $`12r_j`$ of the chosen anchor. Empty remaining syndrome requires no action. The residual Pauli of that group is neutral in a box of diameter at most $`30r_j`$, including the last correction. This also covers groups cleared early. If $`E_m`$ is empty and $`30r_{m-1}`$ is below the carpet span, section 3 proves successful protected recovery.

### Threshold

For local stochastic strength $`p`$, any specified set of $`k`$ errors occurs with probability at most $`p^k`$. The number of ordered witnesses for a $`j`$-chunk rooted at a specified first leaf satisfies $`A_0=1`$, $`A_j\le C Q^{4j} A_{j-1}^2`$ by choosing the first leaf of the second half in a ball. Thus $`A_j\le B^{2^j}`$ for finite $`B`$ since $`\sum j2^{-j}<\infty`$. Distinct leaves are required. Failure probability is at most $`n(Bp)^{2^m}`$ for $`n`$ sites and the largest $`m`$ satisfying the span test. This is stretched exponential in $`L`$ for $`p<1/B`$. No independence or recovery of the hole factors is needed. This completes (ii).

## 5. Scope of perturbative protection

If each perturbing term touches at most $`w`$ sites, every term in degenerate perturbation theory for the ground block at order $`j`$ with $`jw<|V|`$ acts as identity on the global factor tensored with a hole operator. Indeed expand into Pauli words. Intermediate spectral projections and reduced resolvents of the unperturbed stabilizer Hamiltonian multiply each partial word on the code space by a scalar depending only on its syndrome. Final projection requires a neutral word and section 3 applies. Products with intermediate code projections obey the same rule.

For a quantitative restricted version scale the unperturbed gap to one, and write $`H_0+zW`$, $`\|W\|\le1`$ in **total** norm, ground energy zero. On the circle of radius $`1/2`$ the resolvent Neumann series for $`|z|\le1/8`$ bounds the ground-band projection $`P(z)`$ and $`H(z)P(z)`$ uniformly, and $`\|P(z)-P(0)\|\le1/3`$. Use the canonical isometry for real $`z`$, $`P(z)P(0)[P(0)P(z)P(0)]^{-1/2}`$ on the original code. Its compressed Hamiltonian with the inverse square roots on both sides of $`P(0)H(z)P(z)P(0)`$ is analytic and uniformly bounded on this disk. Its power series consists of the words just considered. Cauchy estimates bound the deviation from a spectator global factor for $`|z|\le1/16`$ by $`O((8|z|)^{\lceil|V|/w\rceil})`$. This controls total-norm perturbations only. At fixed local strength the perturbation norm may grow extensively and the isolated-band argument does not settle (iii).

## Finite checks

The script constructs both chain maps, checks commutation and deformation of both families of slices, and exercises local elimination on every single-site Z error of the smallest test. The mathematical layout and threshold arguments are independent of these tests.

## Context and sources

Brell proposed the layout and adapting Bravyi–Haah decoding. Balasubramanian, Davydova and Lin motivate the embedding question but treat a different memory. I give a direct argument for the unchanged Brell interactions, using a subcritical Euclidean layout lemma and a subsystem version of chunk decoding. The graph embedding references give wider context. No prior Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1407) · [arXiv 1411.7046](https://arxiv.org/abs/1411.7046) · [arXiv 2605.10943](https://arxiv.org/abs/2605.10943) · [arXiv 1112.3252](https://arxiv.org/abs/1112.3252) · [arXiv 2302.04727](https://arxiv.org/abs/2302.04727) · [arXiv 2407.19785](https://arxiv.org/abs/2407.19785)
