# Can Translation-Invariant 2D Geometrically Local Classical LDPC Codes Saturate the Bravyi–Poulin–Terhal Bound $k\sqrt{d} = \Theta(n)$?

This directory contains the Physics Commons `[New problem]` proposal and independent calibration suite for whether **translation-invariant** 2D geometrically local binary linear (classical LDPC / biased-noise cat-qubit) codes with $d_n \to \infty$ can saturate the Bravyi–Poulin–Terhal tradeoff $k_n \sqrt{d_n} = \Theta(n)$ (and the associated finite-strip overhead-reduction frontier $kd/n$ for $3 \times 3$-local weight-$\le 4$, degree-$\le 4$ LDPC-cat codes).

## Contents

- `title.txt` — Issue title for `OpenRSI-Foundation/physics-commons`.
- `issue.md` — Full 12-heading proposal matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact $\mathbb{F}_2$ cellular-automaton, Frobenius-collapse, and strip-bound calibration script (`< 0.05s`).
- `verification_output.txt` — Captured deterministic output of `verify.py`.

## Running Verification

```bash
python3 -W error -B verify.py
```

The script verifies:
1. Bravyi–Poulin–Terhal (2010, Lemma 3) Rule-90 cellular automaton exact distance $d(2^p) = 3^p$ ($k\sqrt{d} \sim n^{0.8962}$).
2. Frobenius collapse $w(2^m) = 3$ and sub-quadratic spacetime weight for the weight-4 additive CA $(1 + u + u^2)$.
3. Exact open-boundary $3 \times 3$-local weight-$\le 4$, degree-$\le 4$ LDPC-cat codes on $4 \times 4$ (`[16, 4, 7]`, $1.75\times$) and $6 \times 5$ (`[30, 12, 4]`, $1.60\times$) grids.
4. Strip corridor upper bound $kd/n \le 2H$ and quantitative calibration against Ruiz et al. (*Nature Commun.* 2025) and live QArena `catldpc` records.
