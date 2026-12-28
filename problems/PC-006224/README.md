# PC-6224 · Dielectric-dependent cooling and drift of a 100 nm Janus sphere in a volume calculation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6224) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The polar oscillator example gives about 1.2 nm/s toward the dielectric and about 1.8 s to cool to 300.3 K. With lossless constant susceptibility 1.5 the five meshes point toward gold and give about 24 s on the two finest meshes. The latter speed is unresolved.

These results apply only to the stated model constitutive laws and heat capacities. The two mesh sequences test material dependence. No universal drift direction or named-dielectric prediction is claimed.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10022#issuecomment-8117317303) suggested the lossless control and comparison with [Milton et al.](https://arxiv.org/abs/2405.15061), [the 100 nm estimate](https://arxiv.org/abs/2501.17793) and [Reid et al.](https://arxiv.org/abs/1708.01985).

## Reproduction

Run python3 lossless.py for the [control mesh sequence](lossless.txt).

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Mesh, extinction and trajectory output](trace/check.txt).

## Sources

[Milton et al.](https://arxiv.org/abs/2405.15061), [related weak-response calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/9943).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10022#issuecomment-8117317303) · [Revised argument](proof.md)
