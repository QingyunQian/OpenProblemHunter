# Partial result: A single-cut loss counter and converse calibration for a chiral dissipative class

**Scope (Partial result).** Loss displacement as a winding probe, including in disordered chiral systems, was established via site-averaged launch formulas in **Rakovszky, Asbóth, and Alberti (`arXiv:1611.09670`, Eqs. (10)–(12))**. Because summing displacements over a broad launch window equals summing crossing counts over cuts, our theorem below provides a **per-cut, no-spatial-average, no-disorder-average refinement** of their site-averaged displacement winding formula—paralleling the unitary **GNVW flow index (`arXiv:0910.3675`)**—together with a converse calibration theorem classifying all locally invariant bounded linear crossing counters. **Open gap:** This analysis covers one fixed chiral input/drain block structure with uniform drain loss and linear counters supported on crossings; general conditions and obstructions across arbitrary non-Hermitian invariants (`PC-2239`) remain **open**.

## Model and statement

Use two copies of $\ell^2(\mathbb Z)\otimes\mathbb C^q$ called input and drain. Include local jumps from each drain mode to vacuum with identical rate $2\gamma>0$. The effective one-particle generator in the convention $i\dot\psi=H\psi$ is
$$
 H=\begin{pmatrix}0&A^\dagger\\ A&-i\gamma I\end{pmatrix},
 \qquad A=US,\qquad S=(A^\dagger A)^{1/2}.
$$
Allow any bounded finite-range invertible operator $A$ with $\|A^{-1}\|^{-1}>\gamma/2$. Keep the displayed block structure in the perturbation class. There is a line gap at zero real part: changing drain coordinates by $U$ yields scalar fibers with eigenvalues $-i\gamma/2\pm\sqrt{s^2-\gamma^2/4}$, and shifting by $i\gamma/2$ continuously connects $H$ through this line gap to the chiral Hermitian representative with off-diagonal polar part $U$. This defines the symmetry-constrained gap invariant used here (whether analogous protected counters arise outside this block class or without this margin is left open).

Use a cut projection $P$ onto the right half-line on either copy. For each input mode $j$ do a separate preparation, and let $W_{ij}$ be the total probability of loss at drain $i$. Write $p_i=P_{ii}$. Then
$$
 \boxed{\quad\sum_{ij}(p_i-p_j)W_{ij}
 =\mathrm{Tr}(U^\dagger P U-P)=-\mathrm{ind}(PUP|_{P\mathcal H}).\quad}
$$
This is a sum of opposite crossing counts with unit weight per launch mode. Its orientation gives $+1$ for a one-channel right shift. The right hand side is independent of cut since the difference of two cut projections has finite rank. In the periodic case Fourier expansion gives the winding of $\det U(k)$ in the convention where the right shift is $e^{ik}$. Indeed a displacement $l$ contributes $l$ times the squared Frobenius norm of the $l$th Fourier coefficient, which sums to the integral of $\mathrm{tr}(U^\dagger\partial_k U)/(2\pi i)$.

## Proof

The drain amplitude from the input subspace is $-iU f_t(S)$ with
$$
 f_t(s)= s\, e^{-\gamma t/2}
 \frac{\sin(t\sqrt{s^2-\gamma^2/4})}{\sqrt{s^2-\gamma^2/4}} .
$$
This follows by solving the two-component equation. The total squared norm decays with derivative minus $2\gamma$ times the drain weight and tends to zero uniformly. Thus $2\gamma\int f_t(S)^2dt=I$ over positive times. In particular $W_{ij}=2\gamma\int|(Uf_t)_{ij}|^2dt$ is doubly stochastic.

All commutators with $P$ below are trace class. For detail $[P,A]$ has finite rank and functional calculus for $A^\dagger A$ on a contour around its positive spectrum gives the claim for $S,S^{-1}$ and hence $U$. The resolvent commutator inserts one trace-class commutator between two bounded resolvents. For $f_t(S)$ take a fixed narrow contour around the spectrum of $S$ on which the imaginary part of the square root in the sine has modulus below $\gamma/4$. Both the operator norm and commutator trace norm then decay as $O(e^{-\gamma t/4})$. Absolute crossing sums are integrable by the squared Hilbert–Schmidt norm of $[P,Uf_t]$.

At each time the signed sum before the rate factor equals
$$
 \mathrm{Tr}((Uf_t)^\dagger[P,Uf_t])
 =\mathrm{Tr}((U^\dagger P U-P) f_t^2)+\mathrm{Tr}(f_t[P,f_t]).
$$
The last trace vanishes by pairing opposite crossings of the self-adjoint $f_t$. Integration proves the first equality. For the index equality, the compression of $U$ is unitary modulo compact errors. Its two defects $I-T^\dagger T,I-TT^\dagger$ for $T=PUP$ on the half-line are trace class with traces the right-to-left and left-to-right intensities respectively. Their nonzero-singular-value contributions cancel by polar decomposition. The difference is the kernel dimension minus the cokernel dimension. This also proves stability by Fredholm index invariance under a norm-continuous path of the allowed couplings. Sufficiently small bounded local perturbations preserve the strict singular-value inequality.

Finite windows suffice. On the infinite line just truncate the absolutely convergent sum. For an open finite sample take the observation time and launch window fixed first, then send the boundaries to infinity. Convergence follows by the exponential series of the bounded finite-range generator, since each fixed power on the window eventually agrees, with uniformly summable norm tails on compact time intervals. Take time and then launch window large. This prescription avoids counting a compensating edge or assuming the finite section has a uniform decay gap.

## Converse calibration theorem

Let $c_{ij}$ be bounded real weights, zero if the indices are on the same side. A linear counter $\sum c_{ij}W_{ij}$ is constant under all sufficiently small local changes about **each** member of this class iff
$$
 c_{ij}=C(p_i-p_j)
$$
for a single scalar $C$. The calibration for a unit right-moving mode fixes $C=1$.

For necessity it suffices to test flat couplings $A=sU$, $s>\gamma/2$, with $U$ an arbitrary unitary on finitely many modes and identity elsewhere. Then $W_{ij}=|U_{ij}|^2$. Each finite unitary group is path connected, with all changes on a fixed finite interval, so the value must equal its zero value at identity. Transpositions give $c_{ij}=-c_{ji}$. Three-cycles through two same-side indices and one opposite index force the two crossing weights toward that opposite index to agree. Doing this on both sides proves the formula. Sufficiency was proved above. Equivalently a nonconforming counter already varies somewhere on a flat, topologically trivial path. For a single inefficient detector changing only one direction, a two-mode rotation gives the error explicitly as the weight imbalance times $\sin^2\theta$. This obstruction concerns the preparation and readout even with a perfectly open gap.
