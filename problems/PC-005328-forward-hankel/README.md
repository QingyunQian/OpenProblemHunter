# Necessary and sufficient pole-distribution conditions for partial-wave unitarity of infinite-spin-tower amplitudes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5328](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5328) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give necessary and sufficient positivity inequalities on forward Taylor jets computed solely from the poles. For finite spectra a nearest-pole estimate reduces the spin tail to a finite cutoff and yields a terminating decision procedure for rational locations. The symmetric spectrum (1,5,6) fails by a negative size-five rational determinant.

The ordered formula has a negative literal complex residue at the forward point. I give the answer for that reading as well as for the forward-positive pole coefficient used in the physical question. Infinite products use the stated local meromorphic convergence assumption.

## Sources and relation to previous results

No earlier solution was found for this card.

[Analytic Boundaries of Infinite-Spin-Tower Amplitudes from Hidden Zero](https://arxiv.org/abs/2607.27300) for the products, spacing and physical sign convention, and [Six-point consistency and uniqueness of the Veneziano amplitude](https://arxiv.org/abs/2609.29919) for context on positivity.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A forward Hankel characterization and a finite high-spin cutoff for both pole products. Whole problem under the operational definitions in the question. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
