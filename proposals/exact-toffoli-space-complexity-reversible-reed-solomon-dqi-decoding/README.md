# Minimum Toffoli and Qubit Complexity of Reversible Reed–Solomon Error-Locator and Key-Equation Decoding for DQI

This proposal formalizes the open questions of (1) achieving subquadratic-in-$t$ Toffoli complexity at $O(tm)$ qubit space for coherent reversible Reed–Solomon key-equation / error-locator decoding, (2) Khattar et al.'s Section VII.2 Open Questions 1–3 (`arXiv:2510.10967`) on reducing Dialog/EEA workspace from $\approx 2t$ to $\approx t$ field elements when $Z^{2t}$ is classically fixed, and (3) determining exact minimum Toffoli counts for fixed-radius $(m, t)$ Reed–Solomon error locators and the $[4095, 4025, 71]_{2^{12}}$ DQI OPI benchmark, anchored in Sugiyama et al. (*Inf. Control* 1975), Jordan et al. (*Nature* **646**, 831, 2025), Khattar et al. (`arXiv:2510.10967`), Gu et al. (`arXiv:2610.22367`), and Khattar et al. (`arXiv:2610.23832`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact $\mathbb{F}_{16}$, $\mathbb{F}_{32}$, $\mathbb{F}_{2^{12}}$ verifier exhaustively checking all $23{,}851$ weight-$\le 2$ $\mathbb{F}_{16}$ error patterns, full $t = 35$ DQI Berlekamp–Massey + Chien + Forney decoding, and bit-level reversible $9$-Toffoli Karatsuba multiplication and $18$-Toffoli Itoh–Tsujii inversion circuits over $\mathbb{F}_{16}$ (`< 0.15 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
