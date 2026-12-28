# Excluding large lightcurves by midpoint regression and the curvature of a single shadow

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-91230](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91230) · partial result

For the brightest view, let δ be the ratio of twice the absolute chord-midpoint Jensen gap to the chord-length gap, maximized over projected segments. I prove R² ≤ 2.7(1+3δ²). Any violation of the proposed bound also needs a nonaffine midpoint residual exceeding 26.4% of the equatorial variance.

This proves the bound for near-affine midpoints in a maximizing view, without smoothness or a restriction on the number of faces.

The general problem is open. The estimate has little force at large curvature imbalance.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
