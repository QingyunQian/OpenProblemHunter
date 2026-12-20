# PC-3548 · The same PXP orbit with different transverse instability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3548) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The [argument and comparison](proof.md) change the variational curvature while keeping the periodic bare PXP chain, the orbit, its full leakage and the exact quantum spectrum fixed. At length 32 the exact-chain revival peak is 0.639 despite a projected Jacobi peak of 0.986. We separate the contributions to the amplitude deficit at the variational period. The fixed-chain result concerns what can be inferred without privileging one specific variational manifold.

Reproduce with Python 3.12.3, NumPy 2.4.3 and SciPy 1.17.1 on a CPU with assertions enabled

~~~sh
python3 -B verify.py
~~~

The driver uses single-threaded BLAS. It includes symmetry-sector eigensystems through 24 sites and spectral windows through 32, with a fully unreduced comparison at ten sites. It checks two time meshes and two spectral polynomial degrees. Last digits can vary by platform. See [pxp.py](pxp.py), [coherent.py](coherent.py) and [verify.py](verify.py).

Text and data CC BY 4.0. Original code Apache-2.0.
