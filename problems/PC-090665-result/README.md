# PC-90665 · A spin-independent additive depletion bound and large-spin patch order on the triangular lattice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the spin-1/2 Heisenberg antiferromagnet on the triangular lattice order? Prove 120-degree long-range order in the ground state](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90665)

**Partial result**. Bounds on the corner structure factor for the exact ground states. They separate the thermodynamic upper estimate from a lower estimate on growing but finite patches.

For every spin $`S\ge1/2`$ even the limsup of the maximal ground-state squared order parameter is at most $`S^2-10^{-7} S`$. On the other side, translation-averaged three-color patches of color-graph diameter $`o(\sqrt S)`$ have normalized squared order tending to one, uniformly in sufficiently large tori. The first estimate uses local transverse quantum fluctuations conditioned on the macroscopic color spins.

These are two restrictions on the possible order. The additive constant is small. No thermodynamic lower bound at fixed finite spin, including spin one half, is proved.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
