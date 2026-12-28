# PC-4532 · Ellipticity curvature bounds Taylor response under a fixed band convention

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4532) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** The sign of K tests the second-order yield coefficient. The sharp bound constrains interband Taylor data under intraband calibration. It gives no positive additive fraction of the emitted yield. The explicit band-parameter condition covers the x component of one single-band model.

The flat two-level control uses the bare gap Hamiltonian for the blocks, excluding the drive dipole. The classification changes in a drive-dependent eigenbasis.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python standard library for harmonic integration and distance checks.

## References

[Tancogne-Dejean et al.](https://arxiv.org/abs/1706.02890), [polarization-resolved measurements](https://arxiv.org/abs/1805.10453), [intraband Bloch-oscillation mechanism](https://doi.org/10.1103/PhysRevB.99.014304).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10342#issuecomment-8120199801) · [Revised argument](proof.md)
