# PC-1395 · No connected interactions for any number of seven-balls with local G2 symmetry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Reversible interactions among three or more seven-ball gbits with local G2 symmetry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1395)

**Full solution**. Every connected reversible transformation in the stated representation is a product. The argument works for every finite number of factors, without assuming the full rotation group or an axiom on subspaces.

A commutator varied at one site separates all multiplicity patterns on the other sites. In the vector sector an interaction would require two nonproportional octonionic and ordinary rotation brackets to be proportional.

The product conclusion alone allows the local projections to lie in SO(7). If the stipulated single-system group exhausts the admissible local gates, they lie in that group. The result concerns connected dynamics.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.


## Revision of 25 December 2026

The new derivation spells out why each projector block selects a single multiplicity, including a changed adjoint site.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
