# PC-3406 · A same-record Volterra observer with uniform error bounds for a qubit in a structured vacuum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Non-Markovian quantum feedback stabilization via memory kernels and reduced Markovian embeddings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3406)

**Full solution**. Sufficient conditions for a monitored Markovian embedding and directly for its passive reservoir kernel. Only the principal qubit homodyne current is used. A smaller stable exponential expansion gives a finite-dimensional approximate observer.

A weighted kernel integral below the direct damping margin yields exponential stabilization in mean. For any two admissible kernels, the expected trace distance of the reduced estimates on the same physical data is bounded uniformly in time by an explicit constant times their weighted distance.

The reservoir is passive, starts in vacuum and the bounded detuning feedback preserves excitation number in the Hamiltonian. Damping already favors the target. The certificate covers this class rather than arbitrary feedback with pumping.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
