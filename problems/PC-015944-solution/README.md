# [PC-15944 · Ergoregion instability of horizonless rotating polariton flows and its imprint on spontaneous emission](https://openrsi.foundation/openrsi-physics/commons/p/PC-015944/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Loss thresholds and rotating split states in a finite window of driven polariton disks

**Claim** · partial result

For integer radii 11–20, eight offsets b from 0.001 to 0.010 and amplitude loss 0.004 in the stated units, only m=2 and 3 can be seen growing after loss on the two radial grids, with no growth at many settings. At R=13 the m=2 loss crossing is near b=0.0056, and the seeded bright population collapses at 0.001 but survives splitting at 0.002–0.004 through time 4800, with near-rigid rotation at 0.003 and 0.004. I give the finite-gate, vacuum-seeded spectrum of the linear stage.

Matched coherent pumps, Neumann disk and scalar mean field. Drive offset and confinement change both the instability and its fate. At b=0.001 the m=3 pole grows at R=15 and is quenched at R=20. No post-saturation quantum spectrum, classification of other drives or claim of a universal final state.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Use Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3, one BLAS thread. Run `python3 -IB check.py` for [output](output.txt), including the original finite-gate and time calculations, selected independent spectral replays, threshold calculations and checks of the three new tables. For the full longer regeneration in a clean copy run

```sh
python3 -IB window.py 0 1
python3 -IB window.py --pack
python3 -IB orbit.py 0 1
python3 -IB orbit.py --pack
```

The two numbers are worker index and worker count. Finish every worker before packing.

## Sources

[Polariton analogue-gravity proposal](https://arxiv.org/abs/2311.01392), [stabilized vortex experiment](https://arxiv.org/abs/2507.14539) and [Giacomelli and Carusotto on the conservative instability](https://doi.org/10.1103/PhysRevResearch.2.033139).

Text and data CC BY 4.0. Code Apache-2.0.
