# Work log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The earlier [disjoint result](https://github.com/OpenRSI-Foundation/physics-commons/issues/12726) allows many short X intersections but cannot select adjacent blocks sharing a site. The [one-sided result](https://github.com/OpenRSI-Foundation/physics-commons/issues/12410) uses original linearity. This submission contracts whole connected components of overlapping pairs. It uses a separate argument for the three nonzero parity patterns on two directions, including a weight-six obstruction that is absent for disjoint blocks.

The calculation was developed with OpenAI Codex. The two Python scripts ran on a remote CPU with Python 3.12.3. The family code adapts the patch, rank and connectivity routines from the pinned earlier [family verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/4a75affeb414facee979815df15aa22058b5bb1b/problems/quantum-information/PC-090155-pair-blocks/family.py). This is a partial solution with reproducible finite diagnostics.
