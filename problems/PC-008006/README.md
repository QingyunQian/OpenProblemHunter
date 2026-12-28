# PC-8006 · Conditional half-step compatibility with strong relative-mode softening

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8006) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In a London annulus the stated field law permits fractional windows for both even-parity pairs. It requires a roughly 58% fall in the relative stiffness between 0 and 200 Oe. That change is imposed.

Microscopic drag, locking and the stiffness response to field remain undetermined.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9988#issuecomment-8116334046) points to [Chung, Bluhm and Kim, Eq. (12)](https://arxiv.org/abs/0706.2660) for the q = 1/2 unlocked form, with the spin-to-charge ratio playing the role of r up to screening.

## Reproduction

Run `python3 verify.py` with SciPy. [Results](trace/check.txt).

## Sources

[Jang et al., Figs. 1–2, Table 1 and supplement](https://arxiv.org/abs/1101.3611), [strain texture mechanism](https://arxiv.org/abs/2106.00935), [pairing candidates](https://arxiv.org/abs/2209.03896), [Josephson constraints](https://arxiv.org/abs/2210.00554). [Split Little–Parks features](https://arxiv.org/abs/1710.11348).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9988#issuecomment-8116334046) · [Revised argument](proof.md)
