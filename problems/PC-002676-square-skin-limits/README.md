# Partial result: Aspect-ratio-dependent non-Bloch band theory for higher-dimensional scale-free skin modes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2676](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2676) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (`partial result`).** This submission gives a negative answer to the sequence-independence question on exact squares (nonreal limiting mass `1/6` for side `3m` vs `1/3` for side `3m+2`, both with extensive scale-free skin modes), together with their exact boundary quantization, limiting measures, and scaled intensity law. The joint-cut boundary determinant section only reformulates the exact finite-sample characteristic polynomial and recovers the limit *conditionally* when a sequence-independent limit is already assumed to exist; it does **not** supply a standalone non-Bloch prescription obtaining the limiting measure from the hopping Hamiltonian and scaled shape alone.

No shape-dependent hoppings or added edge terms. The active boundary turns arise by truncating the same Laurent blocks before multiplication. The script checks exact block products and graph decompositions for 67 lengths. The general prescription is a limiting construction with no uniform rate.

## Sources and relation to previous results

No earlier solution found for PC-2676. The boundary-matching method has precedents. Here the dependence on microscopic residue classes survives in the normalized weak measure even at identical finite aspect.

[Geometry-adaptive non-Bloch theory](https://arxiv.org/abs/2407.01296), [strip generalized Brillouin zones](https://arxiv.org/abs/2506.22743), [spectral scaling](https://arxiv.org/abs/2612.18803).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Identical square cuts with distinct weak limits and extensive scale-free skin families. The sequence-independence question, a prescription where there is a shape limit, and the scale-free localization profile. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
