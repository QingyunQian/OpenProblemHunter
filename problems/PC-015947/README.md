# PC-15947 · Outgoing vortex resonances and reflection in a matched infinite channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15947) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10420#issuecomment-8160110873) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/755fb29a02d23375a0342b71bd34034a55d46a39/problems/PC-015947)

**Partial result.** With R=13, L=22, gap 0.10 and m=2 the matched model yields poles near 0.26082−0.06661i and 0.32777−0.07460i. On the stated frequency grid the maximum reflected flux ratio is 0.78262 at bulk damping 0.035 and 1.00683 at 0.002.

Open scattering and selected outgoing poles of the explicitly tapered vortex. The weak-loss gain depends on where the lossy segment ends. Untapered large-radius asymptotics, full pole counts, band edges and cascade predictions remain open.

## Revision

Replaced the port quantity with the unit-incident lead solution. The wall and port sensitivity in the review invalidates using the former gain and fit as vortex observables.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B openlead.py
```

[Output](verification_output.txt). Tests four meshes, outgoing pole residues, reflection phase upon moving the matching plane, both signs of m, three transition locations and two losses. Raw output includes exploratory roots in addition to the two tracked modes.

## Sources

[Fluid of light lecture notes](https://arxiv.org/abs/2512.14194), [rotating fluid superradiance](https://doi.org/10.1103/PhysRevD.109.105024), [waterfall resonances](https://doi.org/10.5802/crphys.278).
