# PC-4666 · Partial result: Unitary frame transport and order-$\hbar^2$ measure ambiguity in a regulated scalar–tensor model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004666/) · **Partial result** · [Proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research record](log.md)

For a 4D inhomogeneous scalar–tensor model with material clock and rods at finite cutoffs in a fixed clock patch, we construct both reduced Hamiltonian kernels and prove via an exact half-density unitary intertwiner that transported states, regulators, orderings, renormalization conditions, and calibrated rod detectors yield identical probabilities and dimensionless power spectra at every $\hbar$ (including two loops and beyond).

This is explicitly presented as a **partial result**, withdrawing any claim to answer the second question of PC-4666 (which physical requirement fixes the metric defining the functional measure). Section 4 and Section 5 of [proof.md](proof.md) distinguish unitary re-representation of one fixed quantization (which preserves observables trivially across all $b^{(\sigma)} = F^\sigma b$) from applying the **same** flat-measure Weyl ordering and lattice-regulator rule independently in each $b^{(\sigma)}$, which produces physically distinct quantum theories differing by explicit field-dependent $O(\hbar^2)$ terms (exact operator shift $\frac{3}{8}(\sigma_0-\sigma)^2 \hbar^2 e^{-\phi/2}$ for $F^{-1}P_\phi^2$ at $a=1/4$) and $O(\delta^2)$ lattice-difference terms. Selecting $\sigma$ among these inequivalent quantizations requires physical input beyond classical frame covariance and unitary transport and remains open here.

Run `python3 -B verify.py` with Python 3 and SymPy for exact algebraic and differential-operator checks. The bounded-operator intertwining supplies the all-orders comparison at fixed cutoffs; no continuum limit is proved.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
