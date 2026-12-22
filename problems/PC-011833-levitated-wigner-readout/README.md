# PC-11833 · Conditional Wigner negativity tests

The pulsed detector model yields an ideal Gaussian-width criterion. Finite-sample confidence and power require stricter calibrated margins and an independent calibration-failure budget. The corrected seven-point test uses importance-weighted deconvolution and a clipped recorded-gain correction. We recompute the seven cat designs with a single trace-one family. Counts are conditional design targets.

[Proof and tables](proof.md) · [Source list](sources.md) · [Outputs](verification_output.txt)

Run **python3 -B verify_all.py** in this directory with NumPy, SciPy, SymPy and mpmath. Include [hex_guard.py](hex_guard.py) for the phase-dependent adversarial case.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Original code Apache-2.0.

The tables require the signed phase map and the joint setting/outcome TV contract in Section 3.3 for both classical and quantum inputs. The strength optimum is for flat integration. The separate degree-13 comparison is a finite grid benchmark, with a better off-grid cubic example.
