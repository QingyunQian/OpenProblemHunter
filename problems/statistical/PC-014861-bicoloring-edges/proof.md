# A two-edge obstruction to equilibrium at the instant of random constraint insertion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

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

for valid moves and zero otherwise, and row sums zero. Each of the $k-1$ new private flips exits at rate one. The shared flip exits at rate one when $j<k-1$ because $w_{k-j}=w_j$, and is blocked at $k-1$. Hence killing is $K_{jj}=k-\mathbf1_{j=k-1}$.

By reversibility on the individual configurations with weights $w_j$ (or on the lumped chain with weights $\binom{k-1}j w_j$), the integrated occupation density relative to the initial mass on the forbidden set is

$$
 g=\int_0^\infty e^{t(L-K)}{\bf1}\,dt=(K-L)^{-1}{\bf1}.
$$

Killing is bounded below by $k-1$, and all allowed neighbour rates are positive. Consequently every entry of the inverse is strictly positive, and
$$
 g-\tfrac1k{\bf1}=\tfrac1k(K-L)^{-1}e_{k-1}>0.
$$

A final configuration with a minority on a **private** new vertex has exactly one forbidden predecessor, with exit rate one and unchanged old edge. Its mass is $Cw_j(1+g_j)$. A configuration with at least two spins of each colour on the new edge has no incoming flux and mass $Cw_j$. Keep the old spins fixed in this comparison. Equilibrium would give ratio $\lambda$, strictly too small. For $k=4,j=1$ the gap is $5/2262$. This disproves equality of probability measures independently of the normalization.

## A nonvanishing test

At fixed $k,\alpha$ the isolated last-edge event has limiting probability $e^{-\alpha k^2}$. The two-edge event has probability tending to $\alpha k^2 e^{-\alpha k(2k-1)}$. Indeed one chooses which of the $m-1$ edges intersects the last in one vertex (probability $k^2/N+O(N^{-2})$ for that edge), then avoids the $2k-1$ vertices in every other draw. The distinct-edge convention gives the same limits by the vanishing repeat probability.

On the appropriate event use the difference between the indicators of the two specified spin patterns, weighting the second by $\lambda$. Fix the shared colour and pick vertices by their labels. This statistic has equilibrium expectation zero and a fixed nonzero conditional output mean. Multiplication by the event indicator and division by $\max(1,\lambda)$ yields a bounded test, giving a strictly positive limiting lower bound on total variation when failure probability vanishes. One can replace ordered graph by final graph **with last edge marked**.

## Boundaries of the argument

The test is specific to first hitting, random sequential Metropolis and retaining the mark. Removing the mark, waiting for relaxation, changing the law of which pending edge is tested, or asking only for extensive observables changes the question. This gives no divergence location and does not determine a bias from bulk return statistics in part (ii).

The verifier solves the killed equations by rational elimination for nine values of $k$. The positivity argument applies without a cutoff.
