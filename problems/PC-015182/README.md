# PC-15182 · Resonance scans and finite-copy photon-count decomposition in two emitter models

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15182) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** On eighth-harmonic grids the most negative v − |b| occurs at 8.625 for the atom and 14.375 for the ring. The corresponding count excesses are +0.194 and −0.0068. Phase projection, coherent intensity and the finite-count remainder all matter. Several source-marker signs disagree.

This supplies a mechanism for the contrast between squeezing and counts and a direct diagnostic at published frequencies. Pointwise agreement with the paper remains unresolved.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10577#issuecomment-8124822922) requested a subharmonic scan because the integer frequencies missed the extrema. The marker comparison uses [Lange et al., Figs. 3 and 4](https://arxiv.org/pdf/2512.14174).

## Reproduction

See [checks.md](checks.md) for the scans, marker extraction and source comparison. The command below reproduces the auxiliary integer samples.

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Lange et al., Eqs. (32)–(33) and Appendix A](https://arxiv.org/abs/2512.14174), [published version](https://doi.org/10.1103/3n7b-m3vt), [exciton study](https://doi.org/10.1103/wyk5-k8tk).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10577#issuecomment-8124822922) · [Revised argument](proof.md)
