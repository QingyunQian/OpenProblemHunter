# Selected redacted development events

2026-12-16, UTC. This record contains tool excerpts and saved search programs. Times are taken from the work files, with surrounding read-only checks grouped by stage. Personal paths, host details and unrelated activity are omitted.

## 15:20–15:23 · Reference and first search

Read [#1108](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108) and its acceptance thread. Retrieved commit d9de6e4b5b86f9752d3da2d39a85850bb1c0368d, inspected the oracle and dumped the arithmetic DAGs. Ran `python3 -m src.check challenger_submission.json --seed 33`.

~~~text
PASS (six-gluon-amplitude-slp-v1) - total_mul_div=90, total_add_sub=25
  tier1_nmhv_135: mul_div=42, add_sub=11, depth=11, nodes=74, points=320, q_points=8
  tier2_nmhv_123_124: mul_div=48, add_sub=14, depth=11, nodes=83, points=320, q_points=8
~~~

15:23:18 · [diag.py](diag.py) enumerated supports using the momentum incidence matrix. For sizes five, six and seven, the counts were 0, 0 and 48. These numerical searches suggest formulas and do not certify a circuit lower bound.

## 15:25–15:27 · Cross products and first passing circuit

15:25:13 · [diag2.py](diag2.py) added the six signed combinations of opposite adjacent diagonals. It returned the following first six-element candidate.

~~~text
5 none
(1, 2, 11, 13, 15, 17) [(1, 3), (1, 4), (3, 6), (4, 6), 15, 17]
[[ 0.5  0.  -0.   0.5  0.5  0.5]
 [-0.5 -1.   0.  -0.5 -0.5  0.5]
 [-0.5 -0.  -1.  -0.5  0.5 -0.5]]
~~~

15:25:36 · [diag3.py](diag3.py) enumerated the remaining alternatives. [Saved output](diag3.txt) includes the doubled coefficients. These historical discovery scripts used NumPy, with an unused SymPy import in the last script. Neither package is needed for verification.

15:26:41 · Ran [generate.py](../generate.py) with the pinned challenger, then `python3 -m src.check` on the output. Tier 1 passed at 41 multiplications/divisions and 24 additions/subtractions. Tier 2 was retained. The combined primary count became 89.

## 15:34–15:46 · Independent checks

15:34:54 · [audit.py](../audit.py) compared channel polynomials and two cross-multiplied rational functions. The enlarged run used 1,280 finite-field and 32 rational points per tier. The reference test suite reported nine tests and OK. An independent clean extraction ran the generator and audit with optimized isolated Python, compared the JSON to the saved file, and passed the reference checker at seed 27049.

The [saved output](../verification_output.txt) records the audit, default checker and expanded replay in that order. The commands are in [README.md](../README.md).
