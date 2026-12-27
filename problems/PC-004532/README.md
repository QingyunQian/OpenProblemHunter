# PC-4532 · Sharp interband response certificate from ellipticity curvature and intraband calibration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4532) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

The helicity-even curvature is an indefinite quadratic form of the first three complex field coefficients. Its positive and negative subspaces give a sharp lower bound on the interband response required by a measured rise. A mixed band derivative alone can reverse the sign at fixed fluence.

Whole diagnostic question. I derive the band and drive variation equations, include interference and detector projection, and construct opposite controls with no interband field and with no band velocity.

The bound concerns the norm of response coefficients in a fixed channel convention. It cannot identify a unique channel fraction from a total yield. The examples test the mechanisms and do not assign channel fractions to particular compounds.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python standard library for harmonic integration and distance checks.

## References

[Tancogne-Dejean et al.](https://arxiv.org/abs/1706.02890), [polarization-resolved measurements](https://arxiv.org/abs/1805.10453), [intraband Bloch-oscillation mechanism](https://doi.org/10.1103/PhysRevB.99.014304).
