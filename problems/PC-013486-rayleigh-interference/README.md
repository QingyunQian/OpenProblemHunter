# Separating quasilocalized and background contributions to Rayleigh damping in glasses

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13486](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13486) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Three matched forcing calculations give the diagonal and interference contributions to the linewidth. I prove a simultaneous-window commutation test for independent channels and exhibit sign reversal between a positive response share and an intervention gain.

The attribution is conditional on a declared soft subspace and a positive harmonic mode-sum kernel. The masked-source test keeps the Hessian unchanged.

## Sources and relation to previous results

No earlier solution found. I give distinct operational decompositions and a commutator, interference and mask-sensitivity test within one sample.

[Sound attenuation](https://arxiv.org/abs/2505.04026), [defects and background](https://pmc.ncbi.nlm.nih.gov/articles/PMC11988416/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A same-glass interference measurement and the obstruction to unique Rayleigh shares. Quantitative allocation protocol and conditions for physically separable contributions despite hybridization. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
