# A quantitative measure of brittleness comparable across yielding tests

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2522](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2522) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I define a rate-extrapolated fraction of regions yielding together, compute it in four protocols on disordered particle bridges, and show why independent shear and compression channels obstruct any nontrivial universal ranking based on separate test records.

The four-test demonstration concerns a specified idealized network. The negative result applies to unrestricted classes containing independent damage channels. Energy conversion requires an unloading law.

## Sources and relation to previous results

No prior matching solution found. I separate a common-coordinate construction from a no-go theorem using indistinguishable records under one protocol.

[Kamani and Rogers on soft-material brittleness](https://pmc.ncbi.nlm.nih.gov/articles/PMC11145261/).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An event concentration index and a product-class obstruction to universal brittleness rankings. Construction and rate removal on a specified family, stress and energy interpretation, and the obstruction to protocol-independent ordering in general. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
