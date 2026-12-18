# Intrinsic versus interaction-induced phantom crossing in DESI-era fits

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-7590](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7590) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Two specified geodesic dark fluid models give identical metric and conserved-number observables, one crossing intrinsically and one with interacting vacuum. A separately calibrated cold-mass contrast and velocity give a nonzero residual even at the density-matching epoch.

Phenomenological proper-time pressure prescription, before shell crossing. The answer separates alternative tracer calibrations and is not a DESI significance measurement.

## Sources and relation to previous results

No prior issue found. Beyond the known dark-fluid splitting I give an explicit crossing, exact number-tracer degeneracy and a signed integrated observable insensitive to matching the initial contrast.

[Dark degeneracy](https://arxiv.org/abs/1911.02618), [coupled dark matter discrimination](https://arxiv.org/abs/2609.19602), [apparent crossing](https://arxiv.org/abs/2604.02204).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A phantom-crossing pair and a signed two-epoch cold-mass residual. Joint observability for specified dynamics and perturbation and tracer prescriptions. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
