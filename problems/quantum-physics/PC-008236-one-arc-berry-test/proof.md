# Recovering Berry's signed local law from intensities on a vanishing angular sequence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**PC-008236 · An equivalence, not a proof of the billiard conjecture.** A single list of points in the scaled plane suffices. Take
$$z_j=(\cos(1/j),\sin(1/j)),\qquad j=1,2,\ldots.$$
They lie on less than a radian of a circle, accumulating at one point. For each observed pattern one may lose the orientation, the mode label and every amplitude sign. No high moments of eigenfunctions are required.

## Test

Choose $m$ uniformly from $1,\ldots,N$, a uniform center $X$ in the billiard, and a **single** independent uniform rotation $R$ for the whole pattern. Put $f(z)=u_m(X+Rz/k_m)$. For centers too close to the wall to sample the unit circle, assign zero to the pattern. This convention has no limiting cost. For every finitely supported list of nonnegative integers $a_j$ test
$$
\mathbb E_{m,X,R}\exp\left(-\sum_j a_j f(z_j)^2\right)
\quad\longrightarrow\quad
\det(I+2A^{1/2} C A^{1/2})^{-1/2},
\qquad C_{ij}=J_0(|z_i-z_j|),\quad A=\operatorname{diag}(a_i).
\tag{1}
$$
The determinant uses just the selected indices. The left side is a bounded measurement of intensities. It concerns the mixture of all modes up to $N$, with no convergence hypothesis on individual modes. One may also encode the list of tests as a single discrepancy by enumerating all such lists and summing their absolute errors with weights $2^{-j}$ starting at one.

**Theorem.** Condition (1) is necessary and sufficient for the full density-one, signed, **unrotated** conclusion in the question. The same holds on any fixed positive-radius circle whose disk does not have Dirichlet eigenvalue one, with any distinct sequence of angles accumulating on that circle. For a dense set on an open arc, one can even restrict all the coefficients to 0 or 1. This result concerns real eigenfunctions. It is independent of any unproved mixing-to-randomness implication.

## Compactness at random centers

Use the Polish space of smooth real functions with uniform convergence of all derivatives on compacts. For bookkeeping take $X$ uniformly on the whole domain. Multiply the rescaled field by a smooth radial cutoff equal to one up to a quarter of $k_m\operatorname{dist}(X,\partial\Omega)$ and zero beyond half of it, and extend by zero. For every fixed disk the chance of a modification tends to zero by continuity from below of area. This also relates the conclusion to conditioning on admissible centers in the question.

Let $\nu_m$ be the law with this convention and no rotation. On centers with enough clearance the local field solves $(\Delta+1)f=0$. On these centers its expected squared $L^2$ norm on any fixed disk of radius $r$, with the clearance indicator included, is at most $\pi r^2$. Indeed integrate first in $X$ for each displacement, extend the eigenfunction by zero and use its spatial mean square one. Interior elliptic estimates bound all smaller-disk derivative norms by that norm on a larger disk. Markov's inequality and compact inclusion with an extra derivative therefore give tightness on each disk as $m\to\infty$. The finitely many initial laws are tight individually. Using summable error budgets over radii and derivative orders gives tightness in the stated space.

Every subsequential limit of the $\nu_m$ is supported on the closed space $\mathcal H$ of entire Helmholtz solutions. It is translation invariant. For a bounded local test of a fixed translation $y$, change the center by $y/k_m$ in the integral. All discrepancies lie in a shrinking boundary layer for either center. Local tests determine the law. These statements also hold for any averages with vanishing mass on each fixed index.

## What intensity determines

Every $f\in\mathcal H$ is real analytic. If $f,g$ have the same squared samples, the real analytic function $(f-g)(f+g)$ on the circle vanishes identically by accumulation of the samples. One of the two factors must vanish identically, since a nonzero analytic factor is nonzero on some open interval. The disk condition then gives $g=f$ or $g=-f$ on the disk and hence everywhere. For radius one the first Dirichlet eigenvalue is at least that of the enclosing square $(-1,1)^2$, namely $\pi^2/2>1$. A straight line would not suffice for this argument: a nonzero odd solution can vanish on the entire line.

The map $f\mapsto (\exp[-f(z_j)^2])_j$ is continuous, with fibers precisely the global sign orbits. Its law determines the sign-symmetrized field law. For instance, choose the representative with first nonzero value positive along a fixed dense enumeration of rational points, keeping the zero field. This is a Borel transversal. The continuous injection restricted to it has Borel inverse on its image by the Borel injection theorem. Average the two signs after inversion.

For the Berry field of law $\gamma$, the right hand side of (1) is the Gaussian integral obtained by diagonalizing the covariance after applying $A^{1/2}$. The tests are precisely all mixed moments of the bounded transformed samples. Polynomial approximation on finite cubes and the countable product law thus identify their full distribution. With dense angular sampling on an arc, duplicate each repeated point by distinct nearby points in a limiting field law. Continuity and bounded convergence restore all powers using only square-free moments. This argument is at the subsequential limit, so no uniform spacing estimate is assumed.

## Removing all averaging

Take a convergent subsequence of the empirical distributions of the **laws**
$$
\Xi_N=N^{-1}\sum_{m\le N}\delta_{\nu_m}\longrightarrow\Xi .
$$
Such subsequences exist by the tightness just proved and relative compactness of the set of laws. The limit is supported on invariant laws on $\mathcal H$: the intersection of the closed tail closures of $\{\nu_m\}$ has full $\Xi$-measure. Integrating bounded continuous test functions, including their rotations, shows that the limiting rotated mixture is obtained by sampling $\nu\sim\Xi$, then rotating it. Applying (1) and the sign-orbit observation gives
$$
\gamma=\int (\varepsilon R)_*\nu\,d\Xi(\nu)\,dR\,d\mathbb P(\varepsilon)
$$
where $\varepsilon$ is an independent fair sign. The pushforward uses $f(z)\mapsto\varepsilon f(Rz)$. Each law in this mixture is translation invariant.

The Berry law is extreme among translation-invariant laws. In fact $J_0(|y|)\to0$ as $|y|\to\infty$, so separated finite Gaussian samples become independent in the limit. Approximation by cylinder functions gives mixing and hence ergodicity. An invariant probability component in a nontrivial two-way splitting would have an invariant density with respect to $\gamma$, thus a constant density. The same extremality applies to mixtures by splitting at a level of a test from a countable separating family if any component varies. Consequently almost every rotated, signed component equals $\gamma$. Since $\gamma$ itself is sign and rotation invariant, $\Xi=\delta_\gamma$.

This holds for every subsequence. Therefore for every positive tolerance, the fraction of individual mode laws outside that weak-metric tolerance tends to zero. A single density-one subsequence follows by using tolerances $1/j$ on successive blocks with thresholds so large that for every subsequent prefix the exceptional fraction at tolerance $1/j$ is below $2^{-j}$. Summing the tail budgets proves density one. Conversely the conjectured local uniform convergence on a density-one set directly gives (1) by boundedness and averaging in the rotation. This proves the equivalence.

## A deterministic sampling error bound

If the ideal point evaluation is replaced by the spatial mean of the **intensity** on a scaled disk of radius $\delta$ about each sample, the error in the left side of (1) is at most $2\delta\sum a_j$ plus the probability of insufficient clearance. Indeed the zero extension of a Dirichlet eigenfunction has gradient norm $k_m\sqrt{|\Omega|}$. Translation by $h/k_m$ changes it in $L^2$ by at most $|h|\sqrt{|\Omega|}$. Cauchy–Schwarz on the difference of squares, integration in the center and the Lipschitz bound for the exponential on the negative half-line give the estimate. It holds before any high-frequency limit. In particular shrinking scaled pixels are permitted and their intensity data require no phase recovery on individual noisy images.

## Prior results and remaining step

[Ingremeau](https://arxiv.org/abs/1712.03431) developed local weak limits and the use of translation ergodicity. [Work on equivalent forms of Berry's model](https://arxiv.org/abs/2305.14906) uses ergodicity to remove orientation averaging. Here the additional step is to recover the whole local sign orbit from intensities on a sequence confined to a short arc, and to allow only bounded, mode-averaged positive tests with a pixel error estimate. The proof supplies no estimate forcing the scalar discrepancies to vanish for a given chaotic billiard. That is the remaining dynamical problem.
