# PC-15929 · Binary trace-norm monotonicity suffices for all noninvertible qubit maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Necessary and sufficient P-divisibility criterion for noninvertible qubit dynamical maps](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15929)

**Full solution**. Both implications for arbitrary pairs of qubit channels. This includes moving affine images and all singular ranks without differentiability or an image nesting hypothesis.

There exists a positive trace-preserving postprocessing if and only if the earlier output dominates the later output in trace norm on every Hermitian input. I give a one-scalar matrix pencil test and an explicit positive extension. The construction reduces the missing Bloch coordinates to a single affine scalar functional.

The propagators are positive and trace preserving. Complete positivity and propagator compatibility across triples of times are not required by this definition.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.


## Revision of 25 December 2026

The extra note gives a physical channel pair where the naive projection fails, and derives the affine coefficient as a weighted projection.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
