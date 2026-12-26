# PC-6879 · In-plane Faraday noise from the differential charging mode of a thin film

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6879) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

The longitudinal bridge current gives an even in-plane coupling on the upper face. The analytically uniform long strip has a noise ratio asymptotic to 4 pi squared times (xi/b) squared. The modeled whole film gives roughly 15 at xi/b=1.

A reciprocal London calculation including both face charges, maps on the pads and bridge and a three-mesh correlation test.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Profiles and ratios](trace/check.txt). Map export is described in the proof.

Partial result. Quasistatic sheet approximation, local planar Thomas-Fermi cost and vacuum surroundings. Sidewall structure, microscopic edge fields and opposite-face correlations remain unresolved.

## Sources

[EMF coupling and reciprocity, including Fig. 8 and the in-plane question](https://arxiv.org/abs/2609.03059).
