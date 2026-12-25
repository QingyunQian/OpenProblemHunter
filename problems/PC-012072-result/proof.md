# Two-dimensional blockade oscillations beyond the slow-drive time on both triangular and kagome lattices

Existence in the allowed site-dependent Rabi version, with every drive nonzero. The observable is the density on an extensive sublattice. The result is a parametrically long prethermal window uniform in both dimensions.

I give static frequency patterns with order-one synchronized contrast for at least $`c/\epsilon^2`$ cycles when the slow drives have size $`\epsilon`$. A first-order cancellation holds even in the presence of other excitations. In the same model some slow spins already change by a size-independent amount in time $`O(1/\epsilon)`$.

## A nonzero-drive construction

Use the convention $`F_i=X_i\prod_{j\sim i}(1-n_j)`$ where $`n`$ projects on the excited state. Choose an independent sublattice $`A`$ and put


```math
H=H_f+\epsilon V,\quad H_f=\sum_{a\in A}m_a F_a,\quad
V=\sum_{b\notin A}v_b F_b,\qquad 1/2\le v_b\le 1 .
```


All $`m_a`$ will be odd positive integers. There are no missing bonds or disabled atoms. For each $`b`$ require that no **nonempty subset** of its fast neighbors admits signs summing their frequencies to zero.

* On the triangular torus with steps $`(1,0),(0,1),(1,-1)`$ and negatives, take side lengths divisible by three. Select $`i-j=0\bmod 3`$ and use $`m_{ij}=1+2(i\bmod3)`$. Each outside site sees precisely $`1,3,5`$. A pair is unequal and a triple has odd sum for any signs.
* Represent kagome as the line graph of honeycomb. From black vertex $`(i,j)`$ the edges of types $`0,1,2`$ go to white vertices $`(i,j),(i+1,j),(i,j+1)`$ respectively. Select type zero and assign $`1+2((i+j)\bmod2)`$ on even tori. Each remaining edge sees frequencies $`1,3`$.

In both cases $`|A|=N/3`$. Take, for instance, the product state with all of $`A`$ excited and the rest empty. The sublattice density obeys


```math
\left|\frac1{|A|}\sum_a\langle n_a(t)\rangle-
\frac1{|A|}\sum_a\cos^2(m_a t)\right|
\le C(\epsilon+\epsilon^2 |t|).
```


The constant depends only on the degree and local ranges. Thus at times $`k\pi`$ and $`k\pi+\pi/2`$ the densities alternate above $`7/8`$ and below $`1/8`$ up to $`c/\epsilon^2`$ periods, with $`c>0`$ and sufficiently small fixed $`\epsilon`$ independent of volume. This statement passes to the two-dimensional thermodynamic limit, or to lower and upper limits for arbitrary nonperiodic choices of slow amplitudes. For periodic coefficients existence of the fixed-time limit follows also by the local argument below.

## The cancellation is local

The fast terms commute, with common evolution period $`p=2\pi`$. Use interaction picture $`V(s)=e^{isH_f}V e^{-isH_f}`$. Each term remains supported within graph distance three of its center since only adjacent fast centers can contribute. Let $`N_a(s)=e^{isH_f}n_a e^{-isH_f}`$, supported in the star of $`a`$. The central identity on the constrained space is


```math
\left[\int_0^p V(u)\,du,\ N_a(s)\right]=0
\quad\text{for all }a\in A,\ s\in\mathbb R .
```


Fix the other slow occupations when considering a particular slow flip $`b`$. If a slow neighbor blocks it, it vanishes. Otherwise take the set $`D_b`$ of adjacent fast sites free when $`b`$ is down. Raising $`b`$ requires all of them down and makes them blocked. The other fast sites have the same evolution in both sectors. In the interaction picture the raising block therefore contains the row


```math
\langle 0^{D_b}|\exp(-iu\sum_{a\in D_b}m_a X_a).
```


The lowering block is its adjoint. Every frequency in this row is a signed sum. For nonempty $`D_b`$ there is no constant term. For empty $`D_b`$ the flip survives but changes no fast availability and acts identically on the remaining fast variables. Consequently that block intertwines the two copies of every $`N_a(s)`$, proving the identity. Requiring the condition only on the entire neighbor set could fail in a partially blocked background.

## Size-independent error

Let $`\mathcal W_t`$ be conjugation of observables by the interaction-picture propagator. For a fixed star operator $`O`$ of norm at most one the integral equation gives


```math
\left\|\mathcal W_p(O)-O-i\epsilon\int_0^p[V(u),O]\,du\right\|
\le \frac{\epsilon^2p^2}{2}
\sup_{u,v}\|[V(v),[V(u),O]]\|.
```


This follows by iterating once with the inner observable fixed and retaining an exact isometric conjugation in the remainder. If $`b_j`$ bounds the number of sites in a radius-$`j`$ ball, the single and double commutators are bounded by $`2b_4`$ and $`4b_4 b_{10}`$ respectively by support intersections. These crude bounds suffice. A partial period costs at most $`2p b_4\epsilon`$.

Take $`O=N_a(t)`$ fixed at the desired observation time. The first-order term disappears for a whole period. Telescope identical period maps using their norm isometry, with the partial period at the observable end. This gives the announced bound for each individual site in **any** state relative to its fast-only evolution. For our product all fast sites start available. For fixed times the usual local limit can also be obtained by subdividing time into small fixed intervals. At nested commutator order $`k`$ the support of each summand grows by at most a fixed number of sites per step, giving a bound of the form $`C_0^k k!`$ up to a fixed polynomial in $`k`$. Thus the short-time power series has a uniform summable tail, and each finite truncation stabilizes locally. Isometry then permits iteration.

## Robustness and a faster comparison in the same system

The estimate survives any additional bounded-range constraint-preserving perturbation with total term norm per site at most $`c_0\epsilon^2`$. In the fast interaction picture these terms acquire only a fixed enlargement of support. The first commutator integral now has an additional $`O(\epsilon^2)`$ contribution and the same double-commutator estimate holds with altered constants. This includes open intervals of static fast-frequency errors. Slow amplitudes were already arbitrary in their interval. The protection is against a specified scale of perturbations, without taking any drive to zero as the sample grows.

For a control demonstrating the different timescales, choose $`v_b=1`$ everywhere. In triangular coordinates put slow excitations at $`(5,6),(6,8),(8,4)`$ around $`b=(7,6)`$. On kagome use $`(5,6,1),(7,6,1)`$ around $`b=(6,6,1)`$. The indicated blockers are independent, disjoint from the neighbors of $`b`$, and together block every fast neighbor of $`b`$. Put $`b`$ in a Pauli-$`Y`$ eigenstate and the remaining sites down. One may repeat these motifs at spacing twelve on compatible tori. Fast sites not blocked by the fixed excitations can also start up since no such site neighbors a superposed center.

Here $`n_b`$ commutes with the fast dynamics. Its first commutator over each period has expectation of magnitude $`p`$ before the factor $`\epsilon`$, since the $`b`$ flip survives in this background and all other slow terms commute with $`n_b`$. The same second-order estimate over $`t=p\lfloor u/(p\epsilon)\rfloor`$ gives an occupation change of magnitude $`u+O(u^2+\epsilon)`$ for sufficiently small fixed $`u>0`$. At the same time the fast density in this periodically decorated product state retains its predicted oscillations with the fraction of initially available sites as contrast. Hence the result goes beyond a first-order small-coupling freeze. The contrast bound concerns the dynamical observable stipulated in the question, without using level statistics as a proxy for oscillations.

The script verifies the two lattice embeddings, the blockers and the integer Fourier cancellations on every possible local subset.

## Context and sources

The question and uniform-drive comparisons are motivated by arXiv:2003.02825, 2504.12383 and 2605.05297. My construction uses integer frequencies on an independent set with a signed-sum condition on every neighborhood. It proves a local operator estimate without assuming a closed collective algebra.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12072) · [arXiv 2003.02825](https://arxiv.org/abs/2003.02825) · [arXiv 2504.12383](https://arxiv.org/abs/2504.12383) · [arXiv 2605.05297](https://arxiv.org/abs/2605.05297)
