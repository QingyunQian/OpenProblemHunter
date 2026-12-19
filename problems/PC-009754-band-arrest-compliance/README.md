# Size dependence of shear-band arrest in metallic-glass tension and compression

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9754](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9754) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The corrected geometry gives k = 35.3553/H for the example. At H = 50 the elastic arrest slip is 1.5556, with prospective damage 0.7778 in compression and 1.9834 in tension. Tensile rupture therefore precedes the putative arrest. I derive separate stability and damage thresholds.

The code computes stiffness from orientation, elastic modulus, length, area, friction and frame compliance. The added ingredient beyond the specimen and machine stiffness test is an independent opening-sensitive failure integral. It is a constitutive hypothesis. The calculation is conditional and has no fitted alloy data.

## Sources and relation to previous results

No previous solution found. I combine loading projection and a normal-traction damage law to distinguish stable slip, unstable arrest and complete failure under matched geometry.

[Band nucleation](https://pubmed.ncbi.nlm.nih.gov/36323768/), [runaway criterion](https://pubmed.ncbi.nlm.nih.gov/26893196/), [shear-affected zone](https://arxiv.org/abs/2003.02565).

[Prior work on shear-band stability and system stiffness](https://www.sciencedirect.com/science/article/pii/S0749641910001099).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
