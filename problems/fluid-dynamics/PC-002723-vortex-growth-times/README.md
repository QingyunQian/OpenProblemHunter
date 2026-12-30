# PC-2723 · Lattice-onset and threshold clocks in finite active vortex ensembles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002723/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14095#issuecomment-8209451734) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/843c6d0718325fcc59819ea7c20af3473c62b507/problems/fluid-dynamics/PC-002723-vortex-growth-times)

**Partial result.** Using first persistent lattice order instead of the 40% enstrophy crossing gives a median-time slope of 1.76. Its paired 10–90% bootstrap range is −0.35 to 6.08. The common-axis RMS of 0.03246 improves to 0.03026 with t80 but rises to 0.03532 with the order clock.

Three close drives in one box do not determine a nucleation exponent. I withdraw the general no-improvement conclusion and any identification of t40 with lattice nucleation.

The reviewer pointed out that t40 probes an early plateau. The new analysis compares four thresholds with a persistent structural clock, using the same time interval and both paired and independent seed resampling.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy. Run python3 -B audit.py against curves.npz and compare [audit.txt](audit.txt). The underlying data and producer files are unchanged. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-002723/)

- [van Kan, Phase Transitions in Anisotropic Turbulence](https://arxiv.org/pdf/2408.02844), discussion of forced shielded vortices and the active-fluid connection.
- [van Kan, Favier, Julien and Knobloch, From a vortex gas to a vortex crystal in instability-driven two-dimensional turbulence](https://arxiv.org/pdf/2308.08789), equations 2.3–2.5, Fig. 3 and Section 3 for the inertial times and threshold.
- [James, Suchla, Dunkel and Wilczek, Emergence and melting of active vortex crystals](https://arxiv.org/pdf/2005.06217), Eq. 1, Fig. 2 and simulation parameters. The present finite box and order test are specified separately.

Text and data CC BY 4.0. Code Apache-2.0.
