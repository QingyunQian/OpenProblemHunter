# PC-6853 · Shifted cleaning grids force unbounded disjointness even for fracton stabilizer codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic disjointness of topological stabilizer codes with restricted-mobility excitations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6853)

**Full solution**. Fixed-dimensional Euclidean lattices with bounded qubit density and bounded generator diameter, including open boxes and periodic tori. No mobility, translation symmetry or bound on the number of logical qubits is needed.

For distance $`d`$ in dimension $`D\ge2`$ the disjointness is $`\Omega(d^{1/(D-1)})`$. The same overlap cap $`c=D`$ suffices for every nonidentity logical Pauli at every size. The construction uses distinct representatives even if cleaning returns the same operator on several grids. The bounded-disjointness alternative is therefore empty in this class.

This concerns geometric stabilizer codes with uniformly local generators. It does not settle arbitrary LDPC codes on non-Euclidean interaction graphs. The gate consequence uses the local-noise-preserving hypothesis of the cited no-go theorem, without assuming the channels themselves are geometric.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
