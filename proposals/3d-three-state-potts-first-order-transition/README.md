# First-Order Phase Transition of the Three-Dimensional Ferromagnetic Three-State Potts Model

This proposal formalizes the longstanding rigorous statistical-mechanics open problem asking whether the nearest-neighbor ferromagnetic **$3$-state Potts model** on the simple cubic lattice $\mathbb{Z}^3$ undergoes a **strictly first-order (discontinuous) phase transition** at its critical inverse temperature $\beta_c(3, 3)$—equivalently, whether its infinite-volume pressure exhibits a strictly positive latent heat $\Delta e > 0$, whether the wired and free Fortuin–Kasteleyn random-cluster measures strictly disagree at criticality ($\phi_{p_c, 3}^1 \neq \phi_{p_c, 3}^0$), and whether the spontaneous magnetization jumps discontinuously ($m^*(\beta_c^+) > 0$). Despite complete resolution of the $2\mathrm{D}$ dichotomy ($q \le 4$ continuous vs. $q > 4$ discontinuous), rigorous $3\mathrm{D}$ Ising ($q = 2$) continuity, rigorous large-$q$ and spread-out finite-range proofs in $d = 3$, and overwhelming numerical evidence of a weakly first-order transition, a rigorous proof for nearest-neighbor $q = 3$ on $\mathbb{Z}^3$ remains open.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission.
- `verify.py` — Quantitative calibration and negative-control suite verifying the exact Fortuin–Kasteleyn identity on the $2 \times 2 \times 2$ cube ($3^8$ spin states vs. $2^{12}$ bond subsets) at $q = 3$, the exact Curie–Weiss mean-field continuous-vs.-first-order dichotomy ($q = 2$ vs. $q = 3$), Baxter's exact $2\mathrm{D}$ latent-heat benchmark, the exact $3\mathrm{D}$ simple-cubic Watson integral $I_{\mathrm{SC}} \approx 0.50546202$, and a deterministic $6^3$ Swendsen–Wang calibration across $\beta_c \approx 0.550565$ (`~ 1.44 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
