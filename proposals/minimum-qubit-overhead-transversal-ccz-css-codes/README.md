# Minimum Physical-Qubit Overhead per Logical CCZ Gate from a Single Transversal Physical CCZ Layer Across Three CSS Blocks

This directory contains the Physics Commons `[New problem]` proposal and independent calibration suite for determining the minimum physical-qubit overhead per logical $\mathrm{CCZ}$ gate $\Omega_{\mathrm{CCZ}}(d) = \inf (n_1 + n_2 + n_3)/r$ (and its finite-register specialization $n_1 + n_2 + n_3 \le 486$) achieved by a single depth-$1$ layer of disjoint physical $\mathrm{CCZ}$ gates acting across three binary CSS code blocks of distance at least $d \in \{3, 4, 5\}$.

## Contents

- `title.txt` — Issue title for `OpenRSI-Foundation/physics-commons`.
- `issue.md` — Full 12-heading proposal matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact $\mathbb{F}_2$ CSS distance and trilinear-overlap verifier (`< 0.05s`).
- `verification_output.txt` — Captured deterministic output of `verify.py`.

## Running Verification

```bash
python3 -W error -B verify.py
```

The script reconstructs and verifies from first principles:
1. Exact CSS parameters, minimum $Z$-distances, weight enumerators $A_d$, and exact trilinear $\overline{\mathrm{CCZ}}^{\otimes r}$ overlap tensors for punctured $RM(1,4)$ `[[15, 1, 3]]` and Haah–Hastings (2018, Table 1) punctured $RM(2,7)$ codes `[[109, 19, 3]]` ($A_3 = 324$), `[[116, 12, 4]]` ($A_4 = 495$), and `[[125, 3, 5]]` ($A_5 = 31$).
2. Steane `[[7, 1, 3]]` negative control confirming failure of the trilinear $X$-stabilizer condition.
3. Quantitative calibration across Menon et al. (2026) tricycle pulses, Wills–Jain–Singh (2026), Haah–Hastings $RM(3,10)$, quantum Singleton bounds, and live QArena `cczpulse` records.
