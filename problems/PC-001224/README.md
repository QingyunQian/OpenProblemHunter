# PC-1224 · Conditional polarimetry sensitivity at illustrative matter couplings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1224) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** For a specified PVLAS-FE bore and gas model I obtain a single-pass ellipticity of 1.36e-15 rad with a 2.15 percent mixing and return envelope and rotation below 2.53e-19 rad at the nominal inverse-power benchmark. The 537000 GeV crossing is illustrative only.

This is a gas-dominated sensitivity calculation. No viable universal-coupling model is excluded.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10027#issuecomment-8117320138) identifies the external constraints, including [Brax and Burrage, Eq. (25)](https://arxiv.org/abs/1010.5108).

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Parameter scan](trace/check.txt).

## Sources

[PVLAS-FE report](https://arxiv.org/abs/2005.12913), Eqs. (159),(160),(161),(162), Table 4 and Sec. 5; [Brax et al.](https://arxiv.org/abs/0707.2801).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10027#issuecomment-8117320138) · [Revised argument](proof.md)
