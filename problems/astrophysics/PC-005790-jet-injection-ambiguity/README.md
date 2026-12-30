# PC-5790 · Sharp deposition limits for a limb-brightened jet with Bohm-capped transverse diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005790/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14306#issuecomment-8211468780) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8cf5eb5fd236c8ceb39ca919da58fe682a336067/problems/astrophysics/PC-005790-jet-injection-ambiguity)

**Partial result.** For the synthetic maps with B constrained to 0.018–0.080 G, continuous density and flux, and a local Bohm cap, the sharp closure of the outer deposition fraction is approximately [0.84238673,0.84384526]. The original [0,1] construction needs extraordinarily fast cross-field transport.

Model-specific sharp bound. The field band is an additional prior. No inference of a measured jet fraction, mechanism for super-Bohm transport or minimum source length is made.

The review identified the transport scale issue. I derive and attain limiting inequalities for spatially variable diffusion, including exact saturation of the Bohm cap.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B transport.py with SciPy to reproduce the [new bounds](transport.txt), including separate quadrature and constructive tests. Run python3 -B verify.py with NumPy and SciPy for the original [synthetic map checks](check.txt).

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005790/)

[Kim et al.](https://arxiv.org/abs/1805.02478) give an M87 lane contrast and kinematic example. [Walker et al.](https://arxiv.org/abs/1802.06166) discuss M87 polarization and motion. [Glaser et al.](https://arxiv.org/abs/2603.26239) investigate anisotropy in Centaurus A. [Hardcastle](https://arxiv.org/abs/1306.1640) studies synchrotron and inverse-Compton emission for varying particle and field distributions. [Laing's radiation notes](https://www-astro.physics.ox.ac.uk/~pfr/hea/hea_lecture3.pdf) summarize the radiative conventions. The two-zone transport solutions and recovery trials use synthetic inputs.

Text and data CC BY 4.0. Code Apache-2.0.
