# Extensively many exact spin-ice excitations within a volume-independent cubic energy window

A finite-volume spectral bound uniform in volume, at the ring-exchange scale. The inverse-length law remains open.

For sufficiently small positive $`\lambda`$ and all large even $`L`$ there are at least $`cL^3`$ excited eigenvectors, counting multiplicity, in $`(E_0,E_0+C J_{zz}\lambda^3]`$ with absolute positive constants. In particular the first distinct gap is bounded above by $`C J_{zz}\lambda^3`$ even when volume is arbitrarily large at fixed coupling.

## Geometry and local expansion

Divide by $`J_{zz}`$ and drop a scalar. View spins as edges of the diamond lattice. Put $`Q_v=\sum_{e\ni v}S_e^z`$ and $`D=\sum_v Q_v^2/2`$. The operator is $`D+\lambda V`$ where $`V`$ is minus the sum of opposite-spin swaps at each vertex. Write $`n`$ for the number of diamond vertices, of order $`L^3`$. The diamond graph is four-regular, bipartite, of girth six. For example from an A site indexed by a primitive cell $`x`$ the B indices are $`x,x+e_1,x+e_2,x+e_3`$ in primitive coordinates. Distinct ordered differences are unique, excluding squares. Three distinct directions in the repeated order $`a,b,c,a,b,c`$ give hexagons. Large periods leave all patches below unchanged.

There is a magnetization-preserving unitary conjugation giving exactly

```math
H'=D+\lambda T_1+\lambda^2 T_2+\lambda^3 T_3+R ,
```

where all $`T_i`$ commute with $`D`$, are bounded-range interactions with bounded per-site norm, and $`R`$ is a sum of supported terms with $`\sum_X |X|^2\|R_X\|\le C n\lambda^4`$.

Here is a construction and the remainder justification. Split each local operator into its energy-change pieces $`O_t`$ for $`D`$, using the matrix elements in the spin basis. Only vertices incident on the support are needed. Changes are integer multiples of $`1/2`$, so this costs bounded support enlargement and bounded norm at each fixed order. Write $`O_0`$ for the diagonal-in-energy piece, $`O_*`$ for the others combined. At orders $`j=1,2,3`$ successively conjugate by $`\exp(\lambda^j S_j)`$ where $`S_j=\sum_{t\ne0} O_t/t`$ for the then coefficient $`O`$ at order $`j`$. It is skew-adjoint and $`[S_j,D]=-O_*`$. Commutators have connected overlapping supports. For clarity, in the three nested exponential expansions, a sequence of $`r`$ brackets starting at one elementary term has total absolute norm summed over choices at most $`C^{r+1}r!`$ because the support size grows at most linearly and the next term must touch it. The initial count is $`O(n)`$, the final squared support factor is $`O((1+r)^2)`$, and summing reciprocal factorials over the three runs gives $`3^r/r!`$. Absolute convergence for small coupling and the claimed fourth-order tail follow, including all higher powers from the three runs. The transformations preserve total $`S^z`$.

## Coefficients away from charges

Let $`X_h`$ exchange the two alternating edge words on a hexagon, zero on all other words. Then

```math
T_1=U_1,\qquad T_2=-4n+U_2,\qquad
 T_3=-8n-12\sum_h X_h+U_3 .
```

Each $`U_i`$ is a sum of bounded local terms supported on both sides by the presence of a defect in a bounded neighborhood. In particular $`|\langle U_i\rangle|\le C\langle D\rangle`$ in any state.

We spell out the local calculation. Put $`S=S_1`$. Before projection to zero energy change the second coefficient is $`[S,V_0]+[S,V_*]/2`$, and the third is

```math
[S,[S,V_0]]/2+[S,[S,V_*]]/3+[S_2,V_0].
```

The last bracket has no zero-change part. A first swap in a charge-free neighborhood creates two unit defects and costs one. A last swap into a locally charge-free configuration has the reverse cost. A short sequence of total change zero starting locally charge-free must end locally charge-free by positivity on the affected vertices. At second order only the reversal works since a changed ice word needs an even cycle. Its coefficient is minus one per unlike pair, four per vertex. At third order the middle step has zero change. Only the middle placement of $`V_0`$ survives, giving $`-S V_0 S`$, with matrix element minus one per allowed three-swap path because the first and last denominators have opposite signs. This argument uses no resolvent across the system.

A returning three-swap path uses each touched edge an even number of times. The three pairs form a triangle in the line graph, necessarily at one vertex. Each of the four triples has one minority spin and two oriented tours, giving eight. A nonreturning path must change six edges forming a simple alternating hexagon. The two matchings and six orders give twelve paths, each with two unit charges between moves.

For precision about locality, expand the brackets into tuples of elementary swaps and their energy pieces. Disjoint commuting tuples cancel, so only bounded clusters enter. Group terms by the set of flipped spins for nonempty net change and by a vertex of the swap triangle or the reversed pair for the returning contributions. Returning terms at second and third order have exactly those shapes by parity, even away from ice. For nonempty net change every contributing connected tuple lies within bounded distance of that set. Thus each group is local, and evaluating its matrix column on a configuration clean in that neighborhood gives the preceding path count. Group adjoint terms together. After subtracting the displayed scalar contributions or ring terms each group annihilates clean columns and rows. Its support projector is bounded by the sum of $`2D_v=Q_v^2`$ in its neighborhood, with uniformly bounded overlap. This proves the estimate. One may equivalently discard brackets of disjoint pieces before the path count: a reversal, an oriented tour or a hexagon matching has overlapping swap or charge neighborhoods linking its steps, and the two outer steps of an on-shell three-step path have opposite energy changes separated by a zero-change step touching the transported defect.

## A uniform supply of coherent rings

Choose at least $`\alpha n`$ vertex-disjoint hexagons for some absolute $`\alpha>0`$ by greedy packing of translates. Orient each cyclically. Removing their edges leaves only even degrees, so orient the rest by Euler tours. Up spins are arrows from A to B. The result is ice, with each chosen hexagon independently reversible. In the equal positive superposition the chosen $`X_h`$ have mean one and all others nonnegative. Subtract the two scalar shifts from $`H'`$ and call its ground energy $`E'`$. This trial gives

```math
E'\le -12\alpha n\lambda^3+C n\lambda^4.
```

In any normalized ground vector $`\psi`$ of $`H'`$ the lower estimate is

```math
E'\ge (1-C\lambda)\langle D\rangle-12\lambda^3\sum_h\langle X_h\rangle-C n\lambda^4 .
```

There are $`O(n)`$ hexagons. Consequently $`\langle D\rangle\le Cn\lambda^3`$ and $`\sum_h\langle X_h\rangle\ge\alpha n/2`$ for small coupling. In particular at least $`c_1 n`$ pairwise vertex-disjoint hexagons have expectation at least $`c_2>0`$, by thresholding and another greedy selection.

## From coherence to the full spectrum

Choose $`\psi`$ in a definite total magnetization sector. Its ground space in that sector is one dimensional by Perron–Frobenius before conjugating: nearest-neighbor exclusion moves on a connected graph connect every fixed-count sector, and the off-diagonal entries are nonpositive. For each selected ring $`i`$ choose one edge and put $`Z_i=2S_e^z`$, $`Y_i=i_{\rm imag} Z_i X_i`$ where $`i_{\rm imag}=\sqrt{-1}`$. These are Hermitian contractions in the sector. The commutator expectation matrix $`\langle[Z_i,Y_j]\rangle`$ is diagonal with diagonal $`2i_{\rm imag}\langle X_i\rangle`$.

The sum of excitation energy numerators for $`Z_i\psi`$ is

```math
\tfrac12\sum_i\langle[Z_i,[H',Z_i]]\rangle\le C n\lambda^3 .
```

Indeed $`D`$ and scalars commute, the defect-supported first and second terms remain so after bracketing with diagonal spins and have bounded overlap, and the third and remainder satisfy the direct norm sums above. Let $`P`$ project in the sector onto excitations of energy at most $`B\lambda^3`$ above ground, omitting ground. The sum of squared norms of the higher projections of $`Z_i\psi`$ is at most $`Cn/B`$.

Inserting the ground projection between each pair contributes zero to the commutator expectation by simplicity. The higher projection contributes a matrix of trace norm at most $`2\sqrt{Cn/B}\sqrt{C'n}`$ by factoring as products of the two column maps and applying Hilbert–Schmidt Cauchy–Schwarz. The contribution with $`P`$ has rank at most $`2\operatorname{rank}P`$ (a Gram cross matrix minus its transpose). Approximating a diagonal matrix of size $`s\ge c_1 n`$ and minimum singular value $`2c_2`$ by rank $`r`$ costs at least $`2c_2(s-r)`$ in trace norm, by restricting to the kernel. Taking $`B`$ sufficiently large gives $`\operatorname{rank}P\ge c_3 n`$. Undoing the unitary proves the assertion.

## Context and sources

I use the physical ring process of [Hermele, Fisher and Balents](https://arxiv.org/abs/cond-mat/0305401). The additional steps are a defect-relative estimate on the dressed operator, a volume-uniform lower bound on ring coherence, and a local commutator rank argument for the exact spectrum.

[Proposal #5024](https://github.com/OpenRSI-Foundation/physics-commons/issues/5024) · [arXiv cond-mat/0305401](https://arxiv.org/abs/cond-mat/0305401)
