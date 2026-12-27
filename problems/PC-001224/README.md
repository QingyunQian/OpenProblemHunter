# PC-1224 · Two-magnet chameleon polarimetry with a bounded scalar return

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1224) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a specified PVLAS-FE bore and gas model I obtain a single-pass ellipticity of 1.36e-15 rad with a 2.15 percent mixing and return envelope and rotation below 2.53e-19 rad at the nominal inverse-power benchmark. The conditional birefringence exclusion edge is about 537000 GeV.

Gives a two-frequency polarimeter prediction with smooth fringes, pressure-dependent background and an explicit bound on coherent scalar return, including a conversion to the experiment's corrected index scale.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Parameter scan](trace/check.txt).

Partial. This covers gas-dominated large detuning away from scalar resonances. Uncertain gas composition, chamber-limited masses and resonant scalar modes preclude an unconditional experimental exclusion.

## Sources

[PVLAS-FE report](https://arxiv.org/abs/2005.12913), Eqs. (159),(160),(161),(162), Table 4 and Sec. 5; [Brax et al.](https://arxiv.org/abs/0707.2801).
