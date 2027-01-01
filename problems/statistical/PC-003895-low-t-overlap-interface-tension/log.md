# Research record for PC-3895

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [original research log](https://github.com/QingyunQian/OpenProblemHunter/blob/c8ee2b5abcd0669fe80f7ee82c28ab3472024cee/problems/statistical/PC-003895-low-t-overlap-interface-tension/log.md) records the first investigation. Results from that version are superseded where the review identified errors. The attached session file is historical.

Finite-size equilibration diagnostics and a conditional test of the proposed random-field mapping. The equilibrium tension, its thermodynamic limit and the disorder inequality for the liquid remain unresolved.

## 2027-01-01 07:18:22 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16051#issuecomment-8255258690)

Recomputed every production window mean and the short versus longer run comparison. Corrected the reference-loop comment. Withdrew the tension, inferred coupling, temperature-ratio and threshold claims. Proved the inversion is circular and derived a separate conditional bound by coupling heat-bath updates.

Run `python3 verify_all.py` with NumPy 2 and SciPy from this directory to reproduce the window, barrier and mapping diagnostics in [verification_output.txt](verification_output.txt). The raw tables are historical. This revision makes no claim of new equilibrium sampling.
