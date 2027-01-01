# Research record for PC-4347

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [original research log](https://github.com/QingyunQian/OpenProblemHunter/blob/7a964ee31b090b05f1aaf45bb56b89ce1f5b965a/problems/condensed-matter/PC-004347-kagome-single-monopole-gap/log.md) records the first investigation. Results from that version are superseded where the review identified errors. The attached session file is historical.

Finite-volume identities, conditional large-flavor expansion and finite-size tests at 8, 10 and 12 flavors.

## 2027-01-01 07:13:56 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15832#issuecomment-8249646549)

Distinguished continuum matching, lattice algebra, conditional saddle asymptotics and fitted size dependence. Corrected the Nf = 10 interpretation and added minimum-size and polynomial-degree sensitivity checks to the replay. Clarified the support assumptions and the sign of the saddle Hessian.

Run `python3 verify_all.py` with NumPy, SciPy and a C++17 compiler. The script checks small cases and refits the archived samples. It does not generate every large-system Monte Carlo run.
