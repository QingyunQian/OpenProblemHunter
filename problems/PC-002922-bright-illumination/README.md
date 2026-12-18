# Quantum illumination target-detection advantage beyond the sub-single-photon brightness regime

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2922](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2922) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For brightness 1 through 1.2, 20000 modes, reflectivity 0.005, thermal background 100 and effective idler transmission 0.90, the equal-prior quantum error is lower by more than 0.013 in absolute probability even against an unrestricted coherent receiver. I give an exact attainable error integral and upper and lower bounds on the optimum gap.

Known phase and fixed parallel mode budget. This is a finite-resource bound on the best gap with an explicit achievable receiver. It does not claim the hetero-homodyne receiver is the optimal quantum measurement.

## Sources and relation to previous results

No earlier solution found for PC-2922. The receiver architecture is prior work. The result is a uniform finite-brightness error certificate with storage loss and a converse using latent amplitudes.

[Radar review](https://arxiv.org/abs/2310.07198), [hetero-homodyne receiver](https://arxiv.org/abs/2303.18207), [correlation conversion](https://arxiv.org/abs/2212.08190), [entanglement-assisted sensing](https://arxiv.org/abs/2309.12629).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A certified finite-mode illumination advantage above one photon per mode. An attainable, strictly positive and statistically resolvable gap over a specified finite interval, including an optimum-gap bracket. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
