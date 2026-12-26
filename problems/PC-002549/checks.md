# Verification notes

* The phase of the Weyl product has modulus one even for indices outside the grid range. Summing the error bound on the unwrapped Fourier lattice therefore also handles aliasing.
* A free step before the first recording changes the ensemble by conjugation. Since the average density is still exactly $I/N$, choosing the ensemble afresh at each final time is legitimate. The same trick cannot be used for one prescribed pure state.
* With $t=1$ a trace interval measurement has exactly the grid-frequency distribution, in agreement with the continuous limit. For an orbit at a wall the small-distance estimate fails, which explains the exceptional-center clause.
* The forward and backward multipliers use fixed block estimates before taking the large dimension limit. Taking the block length proportional to log dimension inside Egorov would need an additional theorem.
* Independently, the cone $|u_{j-1}|\le|u_j|$ expands by at least $2-\nu$ in the derivative recurrence. Exchanging the two coordinates proves the backward statement. The odd perturbation has an even primitive, so the two even-grid phase multipliers are parity invariant. A grid convention for interval boundaries can affect individual eigenstates and leaves the tube estimate intact.
* One may replace the word bound by the generator argument alone for equality of the rates. The separate finite-word estimate certifies a strict gap without invoking Pesin's formula.
