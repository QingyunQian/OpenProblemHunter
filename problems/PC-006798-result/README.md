# PC-6798 · A Laughlin fusion obstruction to Gaussian decay in charge-preserving matching distance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gaussian spatial decay and projected delta-function form of overlaps for charge-sector-unmatched quantum Hall quasiparticle wavefunctions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6798)

**Partial result**. The Gaussian-decay question with several allowed U(1) charges. The global projected-kernel question is separate and remains open here.

At filling $`1/3`$ use four charge-$`1/3`$ holes and one charge-$`2/3`$ hole. There are configurations of minimum separation at least $`d`$ and charge-preserving matching distance $`r\gg d`$ with overlap modulus at least $`c d^{10/3}\exp(-3d^2/2)`$ in magnetic-length units, in the fixed insertion normalization, and at least $`c'\exp(-3d^2/2)`$ for unit vectors. Thus a uniform Gaussian in $`r`$ is impossible. The bound uses only positive bulk density in the thermodynamic limit and finite-volume holomorphic identities.

This is a counterexample to the first assertion for mixed charge lists. It does not treat only identical elementary holes, disprove an error exponential in the within-list separation, or establish screening itself.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
