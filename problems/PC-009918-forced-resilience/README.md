# Early warning of climate tipping under co-varying external drivers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-9918](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9918) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a resolved scalar fold I derive an exact rate-tracking condition. For a larger Lipschitz drift class I give finite-record simultaneous bounds on basin distance and barrier under predictable joint forcing, and prove a local-data obstruction. A rational example resolves losses while recovery speeds up.

The diagnostic requires an identified exit, drift error control and joint coverage or a structural model. It addresses frozen bifurcation resilience. It does not forecast arbitrary forcing paths or claim validation on observational climate data.

## Sources and relation to previous results

No earlier submission found on PC-9918. Beyond local recovery indicators the result bounds both geometric and potential loss using joint forcing neighborhoods, with explicit nonidentifiability outside coverage.

[Climate tipping review](https://arxiv.org/abs/2511.01168), [near-bifurcation scaling](https://arxiv.org/abs/2606.13921), [joint forcing background](https://pmc.ncbi.nlm.nih.gov/articles/PMC11286151/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Simultaneous distance and barrier warnings with correlated drivers and an abstention test. Conditions of validity and an early-warning construction with failure control under interacting forcings, together with a limit on unconditional identification. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
