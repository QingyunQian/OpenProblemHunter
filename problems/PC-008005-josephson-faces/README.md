# PC-8005 · A diagonal-mirror test and mixed-orbital Josephson phase traces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8005) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Partial solution. We give symmetry constraints and illustrative tunneling models. Section 2 tracks orbital and spin signs across the two interfaces. Section 3 adds a nodal real component and a finite parameter box giving both same-side and opposite-side extrema. The opposite-face comparison depends on which interface properties are held fixed. The diagonal mirror pair gives a relative phase test independent of the common phase convention.

Run `python3 -B verify.py` with NumPy. The [calculation](verify.py) compares integration over mixed-band projectors against the closed angular formula, checks contact transformations and computes SQUID currents. All device parameters are illustrative. No sample-specific fit is claimed.

Text and data under CC BY 4.0. Code under Apache-2.0.
