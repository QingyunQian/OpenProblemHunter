# PC-15771 · Empirical transfer of concentration-tertile responses across two perturbations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015771/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14314#issuecomment-8211474246) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/264022089db732764ae8a46efd0591d28604062b/problems/cosmology/PC-015771-concentration-response)

**Partial result.** With signs and sizes calibrated from the primordial-amplitude response, the compensated baryon response gaps have high/low RMS 0.227/0.268. A different amplitude interpolation gives 0.233/0.259.

Partial empirical relation. Neither the signs of the fitted coefficients nor a unique formation scale are derived.

The revision withdraws the half-mass attribution and adds a scale invariance argument and an independent reconstruction from rounded response factors.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B transfer.py with NumPy. See [output](transfer.txt). This checks the tail residuals using the original digitizations and rounded factors from [the archived run](check.txt). The full CAMB calculation in verify.py was not rerun for this revision.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015771/)

- [Barreira, Sec. 4.1 and Fig. 3, CIP response data](https://arxiv.org/pdf/2302.01927)
- [Lazeyras et al., Fig. 4, primordial-amplitude calibration](https://arxiv.org/pdf/2209.07251)
- [Zentner, Sec. VII C, halo formation times](https://arxiv.org/pdf/astro-ph/0611454)
