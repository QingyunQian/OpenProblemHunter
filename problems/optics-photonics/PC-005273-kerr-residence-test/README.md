# PC-5273 · An inverse residence-weight constraint for the Cu2O comparison

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005273/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14175#issuecomment-8210007698) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/65d9dfbca62b392cc150742add6ae92f3f639fc3/problems/optics-photonics/PC-005273-kerr-residence-test)

**Partial result.** The CW contrast solves for a 2.65 microsecond bleaching-weighted residence scale under the specified optical model. At zero two-body loss the half-phase scale depends only on the slab and CW inputs. Nonzero loss constrains the admissible slope-matched kinetics.

Conditional inverse problem. Independent yields, lifetimes and carrier bleaching strengths are unavailable here.

I distinguish the fitted weight from a prediction and exhibit the exact cancellation and a five-scale rescaling test requested in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with SciPy and NumPy and compare [check.txt](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005273/)

[Cavity experiment and supplementary equations](https://arxiv.org/pdf/2401.02868), [bulk phase measurement](https://arxiv.org/pdf/2202.09239), [delayed responses](https://arxiv.org/pdf/2409.14960), [bulk ultrafast measurements](https://arxiv.org/pdf/2508.05806), [paraexciton loss scale](https://iopscience.iop.org/article/10.1088/1367-2630/14/5/055024).
