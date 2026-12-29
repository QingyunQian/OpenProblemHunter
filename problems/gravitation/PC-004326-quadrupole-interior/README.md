# PC-4326 · Inverse design of matched quadrupolar interiors and scale degeneracy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4326) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11985#issuecomment-8174144927) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5314aef691aca07d5ed2d6de6804a7ddbc0965aa/problems/gravitation/PC-004326-quadrupole-interior)

**Partial result.** A deformed Tolman IV collar matches the Zipoy–Voorhees exterior with zero traction, for an explicitly engineered local stored energy. A scale deformation keeps the matching and dominant-energy control but allows arbitrarily large mass as the density increases.

The increment over earlier matched interiors is the combination of a spherical core, uniform shell control, an off-reference material extension and the explicit degeneracy analysis. Each composition uses a different material. The quadrupole and surface are inputs. Finding a forward solution and mass or compactness limits for one physical equation of state remains open.

## Revision

I withdraw the full-solution and equation-of-state limit interpretations. The comparison with earlier gamma-metric interiors and a continuum of rescaled examples explain what this inverse design can determine.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
python3 -B scaling.py
```

[Output](verification_output.txt). Finite differences check the metric and surface. The scale test compares two sequences. Uniformity and divergence follow analytically.

## Sources

[Interior q-metric problem](https://arxiv.org/pdf/1902.03485) · [Quadrupolar fields and the q-metric](https://arxiv.org/abs/1310.5339) · [Connecting the exterior field with the energy–momentum tensor](https://link.springer.com/article/10.1140/epjc/s10052-020-7970-2) · [Anisotropic solutions by gravitational decoupling](https://link.springer.com/article/10.1140/epjc/s10052-018-5606-6) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/gravitation/PC-004326-quadrupole-interior/sources.md)

[Hernández-Pastora and Herrera, Sec. III.C](https://arxiv.org/abs/1607.02315) constructs matched anisotropic sources of the gamma metric.
