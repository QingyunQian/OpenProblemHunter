# PC-14861 · Marked-edge tests for first-hit Metropolis bicolouring and a binary sweep variant

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14861) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12104#issuecomment-8175697920) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c70fcebc66f78a294fc71a23d8cdfbce1569296d/problems/statistical/PC-014861-bicoloring-edges)

[The continuous-colouring solver, Sec. I.2](https://arxiv.org/pdf/2303.14879#page=3) performs heat-bath sweeps until the pending constraint is satisfied. The two-edge proof below concerns first-feasible **single attempts** with Metropolis acceptance for binary hypergraph colouring, retaining the last edge as a mark. It decides neither equilibrium for that continuous solver nor unmarked local statistics.

## Protocol and claim

Fix $k\ge4$ and $0<\lambda<\infty$. Give an edge weight $\lambda$ for a single minority, one for other proper colourings and zero for a monochromatic edge. Take fair independent initial spins and an independent uniform random ordered list of $m=\lfloor\alpha N\rfloor$ edges. The list may be drawn with or without replacement. At each insertion accept immediately if proper. Otherwise wait until the first proper state for the new edge, using independent rate-one flip attempts at vertices with Metropolis acceptance for the **previous** graph. Stop at the last insertion, without an extra sweep. The embedded attempt sequence is random sequential.

Even at densities where success tends to one, the joint output of ordered graph and colours fails to approach the law with the same graph and a fresh weighted equilibrium sample. A bounded local test around the marked last edge suffices, at **any fixed positive** $\alpha$. In particular optimizing the clustering density in this family cannot fix this version of the sampling property.

## One edge

Condition on the edge list. Free vertices remain independent and fair during waits determined elsewhere. If the last edge is an isolated component, each proper target state has initial mass $2^{-k}$. Each of the two monochromatic states contributes its mass equally to its $k$ possible single-flip exits. Thus the singleton to nonsingleton likelihood ratio per configuration is $1+1/k$. Equilibrium requires $\lambda=1+1/k$.

## Two edges at the matching value

Suppose the last edge touches a single earlier edge at a vertex $v$, and no other edge meets their union. The earlier edge acquired its exact target law at its own insertion by the preceding calculation. This law is stationary while other components wait. The pending private spins are still independent fair spins. This argument also holds conditional on earlier success. In the independent-clock construction, waits outside the component use no information from its clocks.

Write $j$ for the number of old private spins opposite $v$, $1\le j\le k-1$, and $w_j=\lambda$ for $j=1,k-1$, one otherwise. Before testing the new edge the mass per local configuration is $C w_j$ with $C$ constant. States proper on both edges contribute this immediately. On configurations with the new edge monochromatic, fix its colour. Old private flips induce the birth and death generator $L$ with rates

$$
 L_{j,j+1}=(k-1-j)\min(1,w_{j+1}/w_j),\qquad
 L_{j,j-1}=j\min(1,w_{j-1}/w_j)
$$

for valid moves and zero otherwise, and row sums zero. Each of the $k-1$ new private flips exits at rate one. The shared vertex switches orientation, so the new old-edge index is $k-1-j$. Put $w_0=0$. Its acceptance is
$h_j=\min(1,w_{k-1-j}/w_j)$.
This is $k/(k+1)$ at $j=1$, zero at $k-1$ and one otherwise. Thus $K_{jj}=k-1+h_j$.

By reversibility on the individual configurations with weights $w_j$ (or on the lumped chain with weights $\binom{k-1}j w_j$), the integrated occupation density relative to the initial mass on the forbidden set is

$$
 g=\int_0^\infty e^{t(L-K)}{\bf1}\,dt=(K-L)^{-1}{\bf1}.
$$

Killing is bounded below by $k-1$, and all allowed neighbour rates are positive. Consequently every entry of the inverse is strictly positive, and
$$
 g-\tfrac1k{\bf1}=\tfrac1k(K-L)^{-1}\left(e_{k-1}+\frac{e_1}{k+1}\right)>0.
$$

A final configuration with a minority on a **private** new vertex has exactly one forbidden predecessor, with exit rate one and unchanged old edge. Its mass is $Cw_j(1+g_j)$. A configuration with at least two spins of each colour on the new edge has no incoming flux and mass $Cw_j$. Keep the old spins fixed in this comparison. Equilibrium would give ratio $\lambda$, strictly too small. For $k=4,j=1$ the gap is $31/2484$. This disproves equality of probability measures independently of the normalization.

## A nonvanishing test

At fixed $k,\alpha$ the isolated last-edge event has limiting probability $e^{-\alpha k^2}$. The two-edge event has probability tending to $\alpha k^2 e^{-\alpha k(2k-1)}$. Indeed one chooses which of the $m-1$ edges intersects the last in one vertex (probability $k^2/N+O(N^{-2})$ for that edge), then avoids the $2k-1$ vertices in every other draw. The distinct-edge convention gives the same limits by the vanishing repeat probability.

On the appropriate event use the difference between the indicators of the two specified spin patterns, weighting the second by $\lambda$. Fix the shared colour and pick vertices by their labels. This statistic has equilibrium expectation zero and a fixed nonzero conditional output mean. Multiplication by the event indicator and division by $\max(1,\lambda)$ yields a bounded test, giving a strictly positive limiting lower bound on total variation when failure probability vanishes. One can replace ordered graph by final graph **with last edge marked**.

## Boundaries of the argument

The test is specific to first hitting, random sequential Metropolis and retaining the mark. Removing the mark, waiting for relaxation, changing the law of which pending edge is tested, or asking only for extensive observables changes the question. This gives no divergence location and does not determine a bias from bulk return statistics in part (ii).

The verifier solves the killed equations by rational elimination for nine values of $k$. The positivity argument applies without a cutoff.


## A separate sweep test in the binary model

For clarity, suppose instead that each failed test is followed by exactly $N$ independent uniform-site heat-bath updates with replacement, then a new test. Conditional on an isolated final edge, before its first test the spins are fair. From a monochromatic failure, as $N\to\infty$ the numbers of updates to its $k$ sites converge jointly to independent unit Poisson variables. This follows from the multinomial generating function. An updated free spin becomes fair, so each spin changes with limiting probability $r=(1-e^{-1})/2$. A further failure retains the fair mixture of the two monochromatic states by symmetry. The escape probability is bounded away from zero, allowing the geometric series over sweeps to be taken in the limit. Relative to the initial per-pattern mass, the final weight for $j$ spins of one colour is

$$
1+\frac{r^j(1-r)^{k-j}+r^{k-j}(1-r)^j}{1-r^k-(1-r)^k}.
$$

For $k\ge6$ this is larger at $j=2$ than at 3, since $t=r/(1-r)<1$ and $(1-t)(t^2-t^{k-3})>0$. These are both nonsingletons, excluding the proposed weight family for this specific binary sweep protocol as well. The proof uses replacement. One randomly permuted sweep updates all free spins and gives uniform proper patterns on this event. This contrast clarifies the role of the checking schedule.


## Scope of the conclusion

The continuous-colouring source tests after heat-bath Monte Carlo sweeps. Its solver, unmarked marginal equilibrium, the insertion-time divergence and the proposed threshold matching from bulk statistics remain unresolved.

[Sources and reproduction](README.md)
