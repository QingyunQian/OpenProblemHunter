# PC-8153 · A conditional fixed-density pressure correction and resolved Vicsek strip profiles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8153) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12100#issuecomment-8175910003) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4cd676ceb38b5c84573e345e8e9c9d96805db466/problems/statistical/PC-008153-vicsek-fixed-density)

**Partial result.** A negative wall excess yields a positive −2p′Γ/L contribution if the direct interaction at fixed core density is smaller. Ten independent runs per width resolve an integrated deficit. At width 24 the pressure is 0.32360 ± 0.00062. The corrected residual is too uncertain to establish the leading asymptotic law.

Conditional identity and finite-width measurement only. The width-by-width comparison uses a finite reference with sensitivity to extrapolation. Neither the origin nor the asymptotic range of the reported force has been established.

## Revision

Replaced the two-layer estimate with four bins per unit length, flatness checks, integrated excesses and paired reference subtraction. The direct-interaction assumption remains unverified.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and NumPy, plus g++ for simulation replay. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). The default program reanalyses the supplied 110 profiles and checks their particle budgets. Use python3 -B verify.py --simulate for the full independent-replica simulation with strip.cpp.

## Sources

[Strong Casimir-like Forces in Flocking Active Matter](https://arxiv.org/abs/2211.02644) · [progress source 2](https://arxiv.org/abs/2609.28593) · [restated as open source 3](https://arxiv.org/abs/2609.28593) · [restated as open source 4](https://irinsubria.uninsubria.it/retrieve/9e645056-bb98-40c6-b6c8-d4e85308b95d/PhD_Thesis_gfava_final_corrected_pdfA.pdf) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/statistical/PC-008153-vicsek-fixed-density/sources.md)
