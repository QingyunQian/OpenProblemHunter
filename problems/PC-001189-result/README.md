# PC-1189 · A finite-shot mean-force tomography certificate for a chain crossing a thermal boundary

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Entanglement-Hamiltonian tomography at strong coupling and nonzero temperature](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189)

**Full solution**. Develop and benchmark compact entanglement-Hamiltonian tomography in a specified nonzero-coupling simulator family, with accuracy conditions for reduced-state and thermodynamic inference.

For a nearest-neighbor XX chain with arbitrary relative boundary hopping and $`\beta\|h\|_\infty\le1`$, logarithmic string length suffices at inverse-polynomial accuracy. I give explicit sample, fidelity and thermodynamic budgets, including the separate scalar calibration.

Analytical simulator benchmark with a solvable interacting spin boundary. No claim of an experimental run or a polynomial bound for general interacting fermions. Tomography alone cannot infer the partition ratio.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
