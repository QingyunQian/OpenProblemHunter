# [PC-15528 · Pseudospin-current back-action on the synthetic skyrmion texture under pump depletion in three-wave mixing](https://openrsi.foundation/openrsi-physics/commons/p/PC-015528/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Diffracting three-wave feedback and parameter-dependent Hall reversals in a skyrmion grating

**Claim** · full solution

I solve a three-envelope paraxial model for a broad pump and tilted idler, derive the transverse-coherence drive and orbital angular momentum balance, and tabulate signed exit slopes across 16 settings of width, coupling, tilt and wavelength ratio. For (w,M,Q,ki/kp)=(0.4,3,20,4) the slope in incident-tilt units changes from −0.02668 to +0.00575 to −0.00211 at peak flux ratios 0, 5 and 9, with numerical reversals at 3.1–3.2 and 7.7–7.8. Changing only w to 0.45 or 0.5, M to 2.5, Q to 16 or ki/kp to 8 removes both reversals at the sampled powers through 12.

Numerical solution for a specified skyrmion family and centered launch. The two sign changes depend on these choices. The measurements are winding-odd photon-current slopes, including nonadiabatic effects, distinct from lateral offsets and from an integer topological index. The data include narrow near-cancellations and do not classify unsampled settings.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` with NumPy 2.2.6, SciPy 1.15.3 and Python 3.12, using one BLAS thread. This reruns the reference study and four changed settings and checks the [scan](scan.txt) and [wider controls](wide.txt) against [output](output.txt). To regenerate all 354 additional propagations from a clean directory use

```sh
python3 -IB scan.py 0 1
python3 -IB scan.py --pack
python3 -IB wide.py 0 1
python3 -IB wide.py --pack
```

For parallel generation replace `0 1` by a zero-based worker index and worker count and finish all workers before packing.

## Sources

[Karnieli et al., Nature Communications 12, 1092 (2021)](https://www.nature.com/articles/s41467-021-21250-z) supplies the undepleted two-component Hamiltonian and poses the feedback question. [Fully nonlinear three-wave geometric phase](https://arxiv.org/abs/2003.03075) treats the complementary plane-wave effect.

Text and data CC BY 4.0. Code Apache-2.0.
