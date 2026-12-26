# No macroscopic arrow of appreciable history weight for Haar-typical spin states

## Choice of dynamics and meaning of the macroscopic test

Take $n$ spins and the full complex Haar law. This law is invariant under time reversal. As a natural dynamics one may take a tilted-field Ising chain with both transverse and longitudinal fields and real, generic couplings breaking spatial symmetries. Complex conjugation in the computational basis reverses the evolution. The result below is uniform in the dynamics, so it applies throughout chaotic parameter regimes without any spectral-statistics assumption.

Use the infinite-temperature equilibrium appropriate to this preparation. Resolve densities of bounded local observables over macroscopic cells to fixed accuracy. A non-equilibrium path must at some time leave a fixed neighborhood of the thermal values in at least one resolved observable. We bound the **total diagonal history weight** of all such paths in either direction. Thus we exclude a non-negligible nonequilibrium history and even a family of individually tiny such branches carrying appreciable total weight. No claim is made about branches of arbitrarily small weight. The test allows different coarse variables for the two arrows and selection of a family after seeing the state.

## A uniform bound that includes the interventions

Let $D=2^n$. Use $T$ time slices, each a projective decomposition of unity. Let $B_j$ be the sum of the labels classed as out of equilibrium at slice $j$ and suppose
\[
 b=\sum_j\operatorname{rank}(B_j)/D.
\]
For the set $E$ of paths hitting any such label form two effects
\[
 A_+=\sum_{\alpha\in E} C_\alpha^\dagger C_\alpha,\qquad
 A_- = U_{\rm tot}^\dagger\left(\sum_{\alpha\in E} C_\alpha C_\alpha^\dagger\right)U_{\rm tot}.
\]
Both lie between zero and identity by successive resolutions from the corresponding end. The traces divided by $D$ are at most $b$. Indeed starting from $I/D$, every unconditional projection channel and every unitary preserves $I/D$, so that the marginal at any chosen slice is exactly the rank fraction. Apply the union bound on the sequential outcome space. Alternatively the two effects have identical trace by cyclicity, though their expectations on a given pure state need not agree. Merely bounding the unmeasured one-time expectations on a pure state would miss the disturbance of earlier projections.

For any fixed positive contraction $A$ with trace fraction at most $b$ and $0<z<1$,
\[
 \Pr(\langle\psi|A|\psi\rangle>b+z)\le 2e^{-Dz^2/16}
 \quad (b+z\le1).
\]
To check this, in an eigenbasis of $A$ use independent mean-one exponentials $X_i$ divided by their sum as squared Haar amplitudes. Set $c_i=\lambda_i-b-z$. The event implies $\sum c_i(X_i-1)>Dz$. For $0\le t\le1/2$, $\log\mathbb E e^{tc_i(X_i-1)}\le t^2c_i^2$ by the power series. Use $t=z/2$. This even gives $e^{-Dz^2/4}$. For $b+z>1$ the event is empty.

Consequently if a catalog of candidate families has an operator norm $z$-net of size $M$ for the pairs of effects (internal net, maximum of the two norms), and all trace fractions are at most $b_*$, then
\[
 \Pr\left\{\exists\,\mathcal F,\pm:\sum_{\alpha\in E_{\mathcal F}}p^\pm_\alpha>b_*+2z\right\}
 \le 4M e^{-Dz^2/16}.
\]
Here $p^\pm$ are exactly the diagonal weights in the question. There is no factor exponential in the number of histories. The net is made before the state draw. The chosen member of the catalog can depend on the draw.

## Explicit admissible catalogs

* All finite descriptions of length at most $n^k$ bits for any fixed $k$ are allowed, including specifications of times and arbitrary refinements with that description cost. Descriptions may invoke exact spectral projectors, with no gap promise for their implementation.
* Continuous choices also work. For example allow a polynomial number of rounds of arbitrary single-spin axes, then bin the bit strings by cell averages, and use the Lüders projections for the bins. One may take any subset of at least $\alpha n$ spins per cell with fixed $\alpha>0$, a polynomial number of cells and even a different collection at each time. For fixed bins an axis perturbation is implemented by conjugation by a product rotation within $O(n\delta)$ of the identity when the axis mesh is $\delta$. Encode an outcome coherently by an isometry into an orthogonal label register. Its perturbation in norm is at most twice the norm distance of the rotation to identity, independently of the number of bins. Telescope those isometries with the free steps, then compress the projector marking the event. The effect changes by $O(Tn\delta)$ in either direction. Arbitrary continuous grid times up to $e^{\mathrm{poly}(n)}$ are allowed for a fixed bounded-strength Hamiltonian since $\|U(t)-U(t')\|\le O(n)|t-t'|$. The conjugation at the final time obeys this estimate as well. Taking a fine enough mesh and one actual member per occupied mesh box gives $\log M=\mathrm{poly}(n)$ for $z=e^{-\kappa n}$, $\kappa>0$ fixed. Discrete binning rules and refinements of polynomial description can be included by a union over descriptions when those rules are fixed in the rotated basis.
* Bins labeling a macroscopic excursion must lie outside an equilibrium band. For the indicated spin averages with eigenvalues $\pm1$, the trace fraction at distance at least $\Delta$ from zero is at most $2e^{-\alpha n\Delta^2/2}$ by the independent fair-bit law of the trace. Union over polynomially many cells and slices still leaves an exponentially small $b_*$. Bounded disjoint block observables give the same conclusion by the product trace. For a sum of bounded overlapping local terms of bounded incidence, color into a fixed number $h$ of disjoint classes. For normalized trace $\mathrm{tr}$, convexity of $\log\mathrm{tr}\exp$ bounds the log moment generating function of the centered sum by the average of those of $h$ times the centered color sums. The latter are $O(nt^2)$ at Laplace parameter $t$ by independence and boundedness. Exponential concentration of a fixed density deviation follows, without commuting different colors.

Take $0<2\kappa<\log 2$. The probability bound is then doubly exponentially small up to the catalog factor. In particular two independently chosen forward and backward quasiclassical families of nonvanishing weight are excluded. This conclusion already applies before imposing decoherence or the unique-past and unique-future conditions, so imposing those conditions cannot restore a macroscopic arrow. The conclusion also holds with subextensive growing cells when $\log T$ plus the log number of cells is little-oh of the smallest cell volume and the stated net bound still holds.

## Relation to coarse events and limits of the statement

For an exactly decoherent family the coarse event probability obtained by first summing its chain operators is exactly the diagonal sum. With imperfect decoherence the error is bounded by the sum of absolute off-diagonal terms within the event. The diagonal-weight theorem needs no such error assumption. Replacing diagonal weights by coherent coarse probabilities requires control of the aggregate error. Pairwise small entries alone can be insufficient.

The proof specializes to a Haar energy subspace of dimension $D_s$ if the evolution and all projections preserve it. Replace trace fractions by shell fractions and $D$ by $D_s$. For unrestricted projections the same concentration argument uses the compressed effects, whose mean is at most $(D/D_s)b$. This weaker version suffices for sufficiently broad shells. Typicality in a tiny low-energy shell with probes leaving the shell does not follow automatically.

The result concerns actual deviations of coarse observables from thermal equilibrium. A deliberately state-encoded, unrestricted family of high-complexity projectors, fluctuations at the equilibrium noise scale, and histories many of whose relevant components have vanishing combined weight are outside the stated conclusion. In this precise macroscopic setting the answer is the non-generic alternative.
