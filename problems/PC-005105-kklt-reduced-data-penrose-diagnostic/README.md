# PC-5105 · A one-path construction of unbounded Penrose ratios in a two-instanton KKLT family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5105) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11055#issuecomment-8174139733) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/56ee21f0ff2a1068b89b0192130d10e355e9342a/problems/PC-005105-kklt-reduced-data-penrose-diagnostic)

**Partial result.** For every 147 ≤ A ≤ 160 in the specified family, with the unshifted supersymmetric point at σ = 0.98 and the uplifted minimum at 0.985, one can prescribe the horizon radius and any positive mass below its Schwarzschild–AdS value. The area ratio is unbounded even at fixed horizon. A second, scale-free test gives strictly stronger ratios from existing smooth witnesses.

I prove a sufficient condition on a single field-space curve for positive-mass violations in the time-symmetric spherical sector. The explicit interval is in the two-instanton KKLT effective model. For actual flux examples I derive a conditional dilation result using the ten published witnesses. No new Calabi–Yau flux vacuum is classified.

## Revision

The new argument constructs data from the radial constraint and verifies the path assumptions off the previously studied A = 146 slice. It retains the earlier withdrawals. The landscape bounds propagate EN's stated input ratios and do not independently check their numerical flux profiles.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3.8+ standard library. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The rational proof checks inequalities in the manuscript. The independent complex-potential integration uses finite differences and 2,048 versus 8,192 Runge–Kutta steps. Only the rational inequalities enter the interval argument. The ten conditional bounds are checked by squaring rational numbers.

## Sources

[N. Engelhardt and R. Nally, Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua](https://arxiv.org/abs/2611.21722), Eqs. 3.2–3.7, 3.22–3.31, Sec. 4 and Table 2. Their A=146 example and ten flux-landscape violations precede this work.
