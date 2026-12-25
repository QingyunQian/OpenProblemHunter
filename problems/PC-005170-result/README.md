# PC-5170 · A stable infrared shared dipole in a two-species rod liquid and its failure in the condensate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Infrared emergence of hybrid multipole symmetries under renormalization group flow](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5170)

**Full solution**. Zero-temperature perturbative RG in two specified phases. The positive example is a one-dimensional crystal with a two-site primitive cell, integer species fillings per cell, gapped cell charges and a gapless polarization mode.

Ordinary hopping produces a relevant common-gradient stiffness at the hybrid condensate. In the second model the physical shared dipole, up to a fixed background, counts mobile rods. At filling $`23/100`$ the exact Gaussian parameter is $`K=961/10000`$. Every local vertex changing dipole has dimension at least $`2500/961>2`$, while all potentially relevant neutral locking vertices are incommensurate. The stability window has nonzero width.

The positive conclusion is low-energy RG stability, not exact conservation of the undressed microscopic operator at arbitrary energy. It does not require breaking translation symmetry dynamically. Translation is by one physical unit cell, not by exchanging its two inequivalent sites.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
