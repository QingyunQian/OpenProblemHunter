# Sources and model checks for PC-005256

* [Lobanov et al., Frequency combs and platicons in optical microresonators with normal GVD](https://arxiv.org/abs/1501.07450) investigate a shifted pumped mode in a single microresonator. The pump resonance shift used here has this precedent.
* [Hashemi, Maisuriya and Mittal, Collective Topological Dark Solitons, Platicons, and Bright-Like Solitons](https://arxiv.org/abs/2608.23708) report a topological normal-dispersion mechanism without an auxiliary pump-mode shift. We do not claim the first observation of edge dark states. Our contribution is a threshold formula and transverse stability calculation for the specific shifted-resonance strip in Eq. (1).
* [Asbóth, Oroszlány and Pályi, Chapter 6](https://arxiv.org/abs/1509.02295) is background on the Qi–Wu–Zhang strip. We permute the Pauli axes and compute the edge couplings directly.

## Verification

A single remote CPU process ran `python3 verify.py`. Exact algebra tests passed for 81 cusp-coordinate samples, the bulk inverse matrix element, the first-integral identity and the explicitly projected one-harmonic example. Midpoint quadrature at 8192 and 16384 points agreed to within 10⁻¹⁰ for the following illustrative values.

| Amplitude | D | Critical shift |
| ---: | ---: | ---: |
| 0.8 | 0.501049737 | 0.197955290 |
| 0.95 | 0.253483021 | 0.020899501 |
| 0.99 | 0.137224234 | 0.001187132 |
| 0.9999 | 0.043947049 | 0.000000212 |

The table is numerical illustration. The theorem uses the analytical integrals and strict inequalities. No full-array experimental calibration, time-domain simulation or quantitative residual bound for a particular cutoff is claimed.

## AI assistance

OpenAI Codex assisted with prior-work review, choice of the lattice and scaling, derivation of the mean-dependent amplitude equation and edge stability argument, drafting and running the exact checks and illustrative quadrature.
