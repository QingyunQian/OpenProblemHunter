# Minimum CNOT Count for Fault-Tolerant Magic-State Preparation in the `[[7, 1, 3]]` and `[[17, 1, 5]]` Color Codes

This proposal formalizes the open circuit-complexity question for direct fault-tolerant preparation of encoded magic states in the two canonical two-dimensional self-dual color codes — the `[[7, 1, 3]]` Steane color code at fault distance $3$ ($t = 1$) and the `[[17, 1, 5]]` 4.8.8 color code at fault distance $5$ ($t = 2$) — anchored in Goto (*Sci. Rep.* **6**, 19578, 2016), Chamberland & Cross (*Quantum* **3**, 143, 2019), Chamberland & Noh (*npj Quantum Inf.* **6**, 91, 2020), Gidney, Shutty, & Jones (`arXiv:2409.17595`), Rosenfeld, Gidney et al. (*Science* 2026; `arXiv:2512.13908`), Gaggioli & Mareček (`arXiv:2611.24852`), and Simsek, Macpherson, Self, & Amaro (`arXiv:2611.04909`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy exact calibration and $\mathbb{Z}[\zeta_8]$ fault-simulation script (`< 0.5 s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
