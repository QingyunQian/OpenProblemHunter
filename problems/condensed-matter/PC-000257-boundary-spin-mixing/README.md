# PC-257 · Boundary mixing eliminates excess entropy in weighted finite-group quantum doubles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When does topological entanglement entropy diagnose intrinsic topological order?](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/)

**Full solution**

A sufficient microscopic and geometric condition for both Levin–Wen and Kitaev–Preskill entropy to equal log |G| is uniform conditional mixing of an auxiliary finite-group spin measure and separated cuts in the stated weighted flat-connection family. The error is exponentially small up to a perimeter factor. The construction allows nonabelian groups, nonuniform filters and nonflat Schmidt spectra. I prove a uniform parent gap for an explicit weak-filter range and give a subclass with exact constant-depth equivalence even for strong filters.

The requested guarantee is a sufficient condition. This does not classify every gapped state. The entropy estimates use neither circuit optimization nor translation invariance. General weak filters have a uniformly gapped path to the quantum double, which need not be an exact finite-depth map. The bounded-cluster construction meets the strict finite-depth convention.

## Reproduction

Run `python3 verify.py` from submission/. It constructs weighted nonabelian S3 states, verifies exact Schmidt blocks by integer arithmetic for connected and disconnected cuts, and checks the local boundary cancellations.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000257/)

[1] [Kitaev, Fault-tolerant quantum computation by anyons](https://arxiv.org/abs/quant-ph/9707021). [Castelnovo and Chamon, A quantum topological phase transition at the microscopic level](https://arxiv.org/abs/0707.2084), on the deformed toric code and the two-dimensional Ising model. In particular persistence of topological entropy in the clean high-temperature Ising regime is prior work.

[2] [Kim et al., Universal lower bound on topological entanglement entropy](https://arxiv.org/abs/2302.00689) and [Han et al., Resolving spurious topological entanglement entropy in stabilizer codes](https://arxiv.org/abs/2604.27053).

[3] Earlier PC-257 work includes [#70](https://github.com/OpenRSI-Foundation/physics-commons/issues/70) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1751) on square-free stabilizers and support bounds for dressed doubles, [#7599](https://github.com/OpenRSI-Foundation/physics-commons/issues/7599) on prime-square CSS codes and [#10702](https://github.com/OpenRSI-Foundation/physics-commons/issues/10702) on general cyclic Pauli codes.

[4] [Bachmann et al., Automorphic equivalence within gapped phases](https://arxiv.org/abs/1102.0842), on spectral flow. [Cha, Naaijkens and Nachtergaele, On the stability of charges in infinite quantum spin systems](https://arxiv.org/abs/1804.03203), for superselection-sector stability results including abelian doubles.
