# PC-11762 · A look-elsewhere-controlled separation certificate and matched-null catalogue calibration for gravitational-wave microlensing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11762) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Claim:** Partial result (methodological look-elsewhere-controlled separation test and catalogue calibration).

## Summary

This partial result provides a generic, computable look-elsewhere-controlled separation certificate for covered lensed and unlensed waveform families—yielding the explicit Gaussian sufficient condition $\rho \ge (q + z_{\beta/M})/(\eta - \epsilon)$ whenever residual post-fit distance $\eta$ exceeds total fractional uncertainty radius $\epsilon$, alongside the single-pair impossibility bound—and a finite-sample matched-null catalogue rank calibration $p_{\mathrm{cat}}(t)$ valid under non-Gaussian noise and glitch artefacts.

### Explicit scope and what remains open

- **ET-specific physical SNR conditions remain open:** this submission is framed as a **methodological partial result**. Computing the worst-case post-fit waveform distance $\eta$ across full **precessing, eccentric, higher-mode** binary templates and **embedded** lens models, together with an empirically justified Einstein Telescope (ET) fractional error radius $\epsilon$ (waveform systematics and detector calibration), remains open.
- **Simplified ET-D illustrative benchmark:** to demonstrate concretely how the abstract certificate formula evaluates on wave-optics numbers, `check.py` includes a self-contained ET-D sensitivity-curve benchmark (Hild et al., [arXiv:1012.0908](https://arxiv.org/abs/1012.0908)) computing exact point-mass wave-optics $F(w)$ mismatches $\eta$ (Takahashi & Nakamura, [arXiv:astro-ph/0305055](https://arxiv.org/abs/astro-ph/0305055)) against fitted non-spinning circular 2PN TaylorF2 inspiral templates (Buonanno et al., [arXiv:0907.0700](https://arxiv.org/abs/0907.0700)). This is explicitly an illustrative non-precessing inspiral-only benchmark, not a full ET physical study.

## Reproduction

Run `python3 -I -W error check.py` in this directory with Python 3.10+ (`numpy` and `scipy` are used for the ET-D wave-optics benchmark). The script checks the Gaussian look-elsewhere bound, exact permutation rank super-uniformity with and without ties, internal ODE-vs-Kummer-series and geometric-optics validation of $F(w)$, and the 10-case simplified ET-D 2PN inspiral-only benchmark.

## Sources

- Hild et al., *Sensitivity studies for third-generation gravitational wave observatories* (ET-D sensitivity model): https://arxiv.org/abs/1012.0908 (ET-D ASD knots extracted from the public Bilby mirror `ET_D_asd.txt` of ET-0000A-18: https://raw.githubusercontent.com/bilby-dev/bilby/main/bilby/gw/detector/noise_curves/ET_D_asd.txt).
- Maggiore et al., *Science Case for the Einstein Telescope*: https://arxiv.org/abs/1912.02622
- Takahashi & Nakamura, *Wave Effects in Gravitational Lensing of Gravitational Waves from Chirping Binaries*: https://arxiv.org/abs/astro-ph/0305055 (Eq. (17) point-mass $F(w)$ and Eq. (18) geometric-optics limit).
- Buonanno, Iyer, Ochsner, Pan, Sathyaprakash, *Comparison of post-Newtonian templates for compact binary inspiral signals in gravitational-wave detectors*: https://arxiv.org/abs/0907.0700 (Sec. III.B TaylorF2 2PN phase).
- Mishra & Ganguly, *Can Eccentric Binary Black Hole Signals Mimic Gravitational-Wave Microlensing?*: https://arxiv.org/abs/2512.02943

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
