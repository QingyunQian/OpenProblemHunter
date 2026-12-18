# Size dependence of shear-band arrest in metallic-glass tension and compression

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9754](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9754) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I project gauge and frame compliance onto an inclined band and solve the slip-weakening law at fixed actuator displacement. A separate tensile damage integral predicts a size window in which compression arrests but tension fractures.

A conditional single-band model with independently calibratable opening sensitivity, preparation and unloading data. No numerical critical diameter for a particular alloy is inferred.

## Sources and relation to previous results

No previous solution found. I combine loading projection and a normal-traction damage law to distinguish stable slip, unstable arrest and complete failure under matched geometry.

[Band nucleation](https://pubmed.ncbi.nlm.nih.gov/36323768/), [runaway criterion](https://pubmed.ncbi.nlm.nih.gov/26893196/), [shear-affected zone](https://arxiv.org/abs/2003.02565).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Separating shear-band arrest and tensile rupture by loading compliance. Size and loading-mode mechanism and geometry-specific decision rules. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
