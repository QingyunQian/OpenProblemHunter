# Sharp stochastic-heating bounds from two ion-scale moments and a support cap

PC-3174 · [Viability and intermittency statistics of stochastic ion heating in highly imbalanced low-beta turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-003174/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For each speed and cross-helicity bin I derive the exact minimum and maximum activation at fixed second and third absolute moments and maximum amplitude. Both extremes have two-point realizations. An example with β⊥=0.09 has at least 350,000-fold rms enhancement but under 8.9% activation. I give conditions converting these into heating fractions and matched-flux range-extension tests.

Conditional bounds within the adopted diffusion formula. The numerical examples are synthetic. They require an independent heating budget and a genuine support cap for the upper bound. Which branch kinetic turbulence follows is unresolved.

Quantify when the intermittency-corrected low-beta diffusion model forces, allows or rules out a substantial share, and separate alternatives as the inertial range grows.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 envelopes.py with NumPy and SciPy. Nine moment and beta combinations are checked with linear programs on supports including both extremizers and 321 uniform grid points. Values agree within 10⁻⁷ in activation. The last three rows test the analytic scaling alternatives.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 envelopes.py`.

## Sources

[Official statement for PC-3174](https://openrsi.foundation/openrsi-physics/commons/p/PC-003174/)

- [Intermittent turbulence as the driver of stochastic heating, equations 4–5](https://arxiv.org/abs/2610.24296)
- [Chandran et al., perpendicular heating prescription](https://arxiv.org/abs/1001.2069)
- [Mallet et al., intermittency and dissipation](https://arxiv.org/abs/1807.09301)
