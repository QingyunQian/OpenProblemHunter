# PC-10440 · Conditional bound and continuum split for compact Lambda-d release

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010440/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13791#issuecomment-8206809349) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/36b54d3d2c6659a5e20a9c3d23b9f784418ac97c/problems/nuclear/PC-010440-hypertriton-release)

**Partial result.** With the specified 1.4 fm well and 10 MeV drive of time scale 5 fm/c, conditional bound probabilities at 30 fm/c are 0.15382, 0.21045 and 0.28418 at the three indicated bindings. Bound-to-continuum odds cancel the assumed survival and initial channel fraction.

Partial model calculation. The initial fraction, survival law, interaction and drive are chosen inputs. No physical breakup probability or general thermal shortfall is established.

This revision isolates the Lambda-d calculation, gives the exact dependence on the two assumed probabilities and limits the precursor comparison to these inputs.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py using NumPy and SciPy. See [recomputed output](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010440/)

- [The Hypertriton Puzzle, Sec. IV](https://arxiv.org/pdf/2410.05569)
- [Three-body halo calculations](https://arxiv.org/abs/nucl-th/9608026)
- [Comparative study of production scenarios](https://arxiv.org/abs/2611.02958)
