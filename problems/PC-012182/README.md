# PC-12182 · Six parties of dimension eight disprove universal product-basis flatness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12182) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Almost every member of an explicit family of AME(6,8) states has no equal-modulus product basis. The exceptional parameter set is closed and has codimension at least 48. A second construction at local dimension 25 works even without quotienting basis phases.

This answers the universal quantifier negatively. Independent fine-scale rotations are controlled by the coarse word. At every possible flat point the probability differential on these rotations has rank at least 384. The space of all six local measurement bases has dimension 336, even allowing arbitrary mixing of the two factors at every site.

## Reproduction

Run `python3 -B verify.py` with a standard Python 3 installation. [Captured output](trace/check.txt) checks both arrays, all balanced wheel cuts and a deterministic sample of the projection identities. The continuum rank estimate and projection argument are proved analytically in [proof.md](proof.md).

The counterexample is an existence theorem with a full-measure family. It does not require inferring nonexistence from a failed numerical basis search. No classification of smaller dimensions is claimed.

## Sources

[AME states and multiunitary matrices](https://arxiv.org/abs/1506.08857) and [the second reference in PC-12182](https://arxiv.org/abs/2401.01671).

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

It shows the dimension-25 construction, the added graph-state check, the reduction to dimension eight, both test outputs and the uniform rank argument. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
