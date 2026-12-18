# Quantum extremal-surface stationarity from optimal recovery

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14482](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14482) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The recovery extremum minimizes reference leakage. Two one-particle spectator profiles can have unitarily equivalent decoding problems and distinct bulk entropy slopes at the same cut. I give the local commutator test, the sharp tangent-space coverage condition under first-order calibration, and a stability bound involving the lift norm.

This answers the kinematic implication. A bulk dynamics tying the geometry to the spectator would be additional structure. The finite checks illustrate the obstruction and the lift identity.

## Sources and relation to previous results

No earlier Commons solution found for PC-14482. The distinction between calibrated area and a quantum shape derivative motivates the comparison of locally equivalent optimizations here.

[State-dependent geometries](https://arxiv.org/abs/2603.13475) and [calibrated proto-area](https://arxiv.org/abs/2606.22598).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A spectator obstruction and a quantitative shape-derivative transfer theorem. Whether the stated recovery optimization alone implies surface stationarity and which response and coverage conditions are required for the inference. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
