# Why do the glass nonergodicity slope and elastic moduli correlate with liquid fragility?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2037](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2037) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

I derive the frozen density variance from a two-variable Gaussian preparation and freeze, obtaining α = 3(K₀/G_g)/4 for this protocol. The two-conformation gate yields a family threshold and an intervention that changes fragility at matched fast observables.

The derivation no longer needs a common adjustable prefactor for the frozen variance. I separate the established shoving relation and compressibility split from the new gate, threshold and compensation test. This suffices within the model. An experiment is needed to establish the preparation and gate mechanisms in a particular liquid.

## Sources and relation to previous results

No earlier solution for this card found. I use elastic activation and harmonic scattering, separating frozen-density fluctuations from temperature softening and giving a fixed-fast-data intervention.

[Scattering correlation](https://arxiv.org/abs/cond-mat/0311305), [compressibility and fragility](https://arxiv.org/abs/cond-mat/0401088).

[Dyre (2006), Eq. 9](https://doi.org/10.1103/RevModPhys.78.953) and [Buchenau and Wischnewski (2004)](https://doi.org/10.1103/PhysRevB.70.092201).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
