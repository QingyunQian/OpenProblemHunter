# PC-4066 · A sign threshold for number rigidity in periodic and spatially averaged hard-wall Riesz gases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We prove a dichotomy for every subsequential limit of the two specified ensembles. For s > 0 the law after inserting an independent uniform point in a unit cube has bounded relative entropy with respect to the original law, implying a uniform positive count prediction error. For s <= 0 the number in every bounded set is exterior measurable. A multiscale argument handles the logarithmic case. In particular the result addresses the planar negative range and both sides of zero in dimensions at least three.

Partial classification relative to the question, which also asks about other boundary selections. The two constructions here agree on rigidity. No limit uniqueness, sharp cutoff independence of free energy, or verdict for general traps is asserted. We provide a new proof of the overlapping non-rigidity statement, not a line-by-line certification of the earlier manuscript.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. A small exact-enumeration analogue checks the energy, entropy and relative entropy decomposition, with rational tests of the interscale bound. The continuum proof uses the linked analytic estimates. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-4066](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4066)
- [Our companion on the coarse field, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/0ab1ba09d7e13bda55de7ccb31df0b371a5ad608/problems/PC-004060-riesz-periodic-canonical-dlr/proof.md) and [submission #4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396)
- [Shmalo, Number non-rigidity in bulk limits of canonical Riesz gases](https://zenodo.org/records/24768716)
- [Thoma on Coulomb non-rigidity](https://arxiv.org/abs/2303.11486)
- [Dereudre and Vasseur on circular Riesz gases](https://arxiv.org/abs/2104.09408)
- [Leblé on planar logarithmic rigidity](https://arxiv.org/abs/2410.04958)
- [Rigidity via optimal transport in one dimension](https://arxiv.org/abs/2510.17257)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
