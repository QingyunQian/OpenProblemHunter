# Necessary and sufficient pole-distribution conditions for partial-wave unitarity of infinite-spin-tower amplitudes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5328](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5328) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result** — finite high-spin cutoff and terminating decision procedure for rational finite spectra, explicit symmetric counterexample `(1,5,6)`, and forward-jet Hankel moment restatement of Legendre positivity.

By the moment identity $m_\ell = \sum_j c_j [j(j+1)]^\ell$, the forward Hankel inequalities are an equivalent moment-problem restatement of the nonnegativity of all Legendre partial-wave coefficients (the definition of unitarity in PC-5328) rather than an explicit closed-form condition in the pole locations, and for infinite spectra they yield no finite or effective test. The specific new contributions are (i) the finite high-spin cutoff $J$ with a terminating exact decision procedure for finite spectra at rational pole locations, and (ii) the explicit counterexample $(1,5,6)$ for the symmetric amplitude (failing via a negative size-five rational principal determinant at $h=5$). Explicit pole-location conditions for general and infinite spectra remain open.

The ordered formula has a negative literal complex residue at the forward point. I give the answer for that reading as well as for the forward-positive pole coefficient used in the physical question. Infinite products use the stated local meromorphic convergence assumption.

## Sources and relation to previous results

No earlier solution was found for this card.

[Analytic Boundaries of Infinite-Spin-Tower Amplitudes from Hidden Zero](https://arxiv.org/abs/2607.27300) for the products, spacing and physical sign convention, and [Six-point consistency and uniqueness of the Veneziano amplitude](https://arxiv.org/abs/2609.29919) for context on positivity.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result on PC-5328 under the operational definitions in the question: finite high-spin cutoff and terminating rational decision procedure for finite spectra, symmetric-amplitude counterexample `(1,5,6)`, and Hankel moment restatement of unitarity; explicit pole-location conditions for general and infinite spectra remain open. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
