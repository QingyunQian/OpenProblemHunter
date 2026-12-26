# PC-12856 · A five-qubit unitary with no causally faithful finite CPTP circuit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12856) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The answer is negative. My explicit monomial five-qubit unitary has four absent input-output influences. Every finite circuit implementing it exactly must introduce at least one of those four paths, even with arbitrary local channels, entangled preparations and discarded environments.

This resolves the exact finite-dimensional channel question. The proof separates the phase derivative from every gate contribution using a common diagonal functional. Semialgebraic selection excludes a single fixed transcendental parameter against all finite architectures.

## Reproduction

Run `python3 verify.py` with standard Python 3.8+ from this folder. Compare with [the recorded output](trace/check.txt). Expected results are exactly four absent edges, 324 rectangles, all component sums zero and witness squared norm eight.

No approximation lower bound is claimed. The proof permits architecture and all gate entries to depend on the target.

## Sources

[Barrett–Lorenz–Oreshkov setting](https://arxiv.org/abs/2502.04168), [lattice classification for unitary gates](https://arxiv.org/abs/2508.11762). The smooth-rigidity and semialgebraic method builds on [Folkertsma, Grinko, Muuss and Speelman](https://arxiv.org/abs/2609.40228).
