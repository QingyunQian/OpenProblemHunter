# PC-7431 · An exact adaptive bandwidth converse for wavelength-channel Kerr compensation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7431) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

On a specified dispersive split-step link with ten accessible auxiliary streams, the optimal SNR gain for B reads equals 10 log10[(1−v²u¹²)/(1−v²u^(12−B))] with v=3/4 and u=113/128. Every budget below ten has a strict loss. At five reads the optimum is 0.578661 dB and cubic compensation attains 0.437011 dB.

The converse allows arbitrary adaptive receiver code. Subset backpropagation attains equality with bounded precision and delay. A separate calculation gives the best first-order intensity projection under the same fixed sample allocation.

## Reproduction

Run `python3 -B verify.py` for [the eleven budgets](trace/check.txt). Conditional mean, variance and cubic-risk tests use exact fractions.

A fixed raw side-bandwidth model and sampled split-step XPM link with discrete noise. No lower bound for unrestricted data movement or distributed Kerr propagation is claimed.

## Sources

[Optical communications roadmap](https://pure.tue.nl/ws/portalfiles/portal/345464159/Agrell_2024_J._Opt._26_093001.pdf), [inter-subband backpropagation](https://arxiv.org/abs/2605.14481), [Volterra compensation](https://doi.org/10.1038/s44172-026-00696-3).
