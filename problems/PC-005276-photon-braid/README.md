# PC-5276 · Conditional finite-array winding calculation and a photon-lifetime budget

A six-photon 339-site design uses a rational correction of a Fourier-interpolated ring detuning. The physical zero mode is exactly a site-rescaled two-hole state even at finite band splitting. A gap comparison using the 18,564-dimensional band eigensolve gives a conservative path estimate $0.0224U$. A moving cap has deficit 0.490–0.512 across 601 angles. Matching the same equatorial winding with the other hole at opposite poles gives $1.05482\pi$ modulo $2\pi$, a finite-size semionic full winding. A fixed rotation bias implements exact following using only on-site time variation. The frozen reference cancels the dynamical contribution to within 0.013 rad in the specified slow interferometer. We quantify loss and visibility requirements and also give an unassisted adiabatic bound. At U/(2π) = 1 MHz the sufficient one-photon lifetime for the slow reference protocol is about 26 s. Even the faster geometric transport requires about 37 ms for the stipulated loss budget, before readout.

Conditional theoretical partial result. No compatible realization of initialization, nonlocal couplings, site controls and phase-sensitive collection is established.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5276) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Run `python3 -B verify.py` for both pin arrangements and the transport scan. Run `python3 -B budget.py` for [gap and coherence budgets](budget.txt), and `python3 -B band.py` for the [size and latitude study](pilot.txt). Use Python 3.12, NumPy 2.4 and SciPy 1.17. The design requires a programmable analog resonator network. See the explicit distinction between geometric phase, total phase and the frozen reference in the [solution](proof.md).

Text and data under CC BY 4.0. Code under Apache-2.0.
