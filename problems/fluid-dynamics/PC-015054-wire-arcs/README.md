# PC-15054 · Drive-resolved test and radius mismatch of a one-branch nanowire drag model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015054/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14134#issuecomment-8209736089) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f4ec35cd81c02099045145e47a2a06137e1d880a/problems/fluid-dynamics/PC-015054-wire-arcs)

**Partial result.** The drag fit gives a normalized centre 0.434 versus 0.499. In the suggested 0.27–0.40 Vrms bracket and rms force convention the predicted radius ratio is at least 1.0006 versus 0.888. Independently read Fig. 3 apex fractions decrease from about 0.718 to 0.623 over 0.35–0.50 Vrms, compared with 0.776 to 0.638 in the model.

The harmonic geometry is conditional. The radius is not reproduced, the drive of Fig. 4 is unresolved and no single calibrated drag law is validated.

The reviewer suggested the drive bracket and independent sweep comparison. I drop the apex-selected calibration and add Fig. 3, with a relative voltage test that does not require a velocity gain and an explicit peak versus rms sensitivity.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Save the linked Fig. 3 as f3.png and run python3 -B audit.py f3.png. Compare [audit.txt](audit.txt). The program checks the file identity and uses the explicitly transcribed rows. The original Fig. 4 and 5 parameter extraction is in [verify.py](verify.py) with the archived [output](check.txt), requiring NumPy, pdfimages and the publisher PDF as its argument. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015054/)

- [Midlik et al., Hysteresis and Multistability at the Transition to Turbulence Probed with a NEMS Wire in Superfluid Helium](https://link.springer.com/content/pdf/10.1007/s10909-026-03414-7.pdf), Eq. (4), Sec. 3 and Figs. 3–6, primary experimental input.
- [Lester et al., Observation of roton emission from a quantized vortex](https://arxiv.org/pdf/2604.06498), Fig. 2, a different resonator and temperature, excluded from the fit.

[Midlik et al., Fig. 3, direct graphic](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs10909-026-03414-7/MediaObjects/10909_2026_3414_Fig3_HTML.png)
