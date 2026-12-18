# Quantum extremal-surface stationarity from optimal recovery

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14482](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14482) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — (i) a negative answer to whether optimal recovery alone implies quantum extremality **conditional** on counting the fixed spectator rails as bulk-field entropy between $A$ and $X$ rather than fixed edge/area entanglement of the encoding, and (ii) a **conditional** first-order transfer criterion taking calibration ($dI(R:E) = c\,dQ\circ D + e$) and dense range of $D$ as assumed hypotheses (neither verified on a concrete code). Note that `check.py` checks only two elementary rational arithmetic identities and computes no entropy, Schmidt spectrum, or shape derivative.

The recovery extremum minimizes reference leakage. Conditionally on identifying fixed spectator-rail excitations with bulk-field entropy across the cut, two one-particle spectator profiles can have unitarily equivalent decoding problems yet distinct bulk entropy slopes at the same cut. Under assumed first-order calibration and coverage of $D$, I give the local commutator test, tangent-space coverage condition, and stability bound involving the lift norm.

This is a conditional kinematic analysis (calibration and coverage are not verified on a concrete code, and fixed rail entanglement could alternatively be classified as encoding edge/area data). `check.py` tests only elementary rational density-integral and matrix-lift arithmetic identities.

## Sources and relation to previous results

No earlier Commons solution found for PC-14482. The distinction between calibrated area and a quantum shape derivative motivates the comparison of locally equivalent optimizations here.

[State-dependent geometries](https://arxiv.org/abs/2603.13475) and [calibrated proto-area](https://arxiv.org/abs/2606.22598).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: conditional spectator obstruction and assumed-calibration shape-derivative criterion (calibration/coverage not checked on a concrete code; fixed spectator rails treated conditionally as bulk-field entropy). The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the two elementary rational arithmetic identity checks (no entropy, Schmidt spectrum, or shape derivative is computed). These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
