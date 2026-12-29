# PC-5719 · An unforced tilted dipolar density test and the limits of a three-mode classifier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5719) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8159713022) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/86436ec3f8e61250c773dfbc998c573628934cb4/problems/PC-005719)

**Partial result.** Local sixfold order and a strongly oriented modulation appear in separate trapped relaxations. Removing the nonlocal interaction at fixed zero-wave-number coupling suppresses both. The conservative three-mode rule leaves all four tests unclassified when mismatch is included.

An effective trapped-gas diagnostic under explicit parameter choices. This does not classify the experimental transition, certify phase coherence or locate a thermodynamic phase boundary.

## Revision

Replaced externally imprinted patterns with spontaneous density modulation in a tilted kernel and reported the failed classifications explicitly.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B unforced.py
```

[Output](verification_output.txt). Three grids, four parameter settings, matched local controls and separate morphology and closure tests.

## Sources

[Experiment](https://arxiv.org/abs/2608.20327), [TeGPE comparison, Fig. 6](https://arxiv.org/abs/2610.28621).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9929#issuecomment-8115278641) identified the linear control, offset error and differing experimental parameters.
