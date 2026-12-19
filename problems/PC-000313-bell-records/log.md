# Work log

We matched the statistics of the $XX$-parity counting observable in two $ZZ$-parity sectors of the same two-site cells under a single time-reversal-invariant Hamiltonian. Site phases give the conditional record overlap. We verified both sectors in the computational basis.

We reviewed the official entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results and finite checks including two separate runs of the release script. The catalogue uses a snapshot of the public Physics Commons indexes. The records are a partial extract, not a full transcript. Private paths, credentials and unrelated activity have been excluded.

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code and writing.

## Revision (addressing review)

In response to review feedback, we revised `proof.md`, `README.md`, and `check.py` as follows:

1. Downgraded the claim from `full solution` to `partial result` and stated accurately what the construction shows: equal low Boltzmann entropy and equal entropy growth do not by themselves imply record formation for an arbitrary choice of macroprojectors and Hamiltonian, while the question for the physical thermodynamic Past Hypothesis macrostate remains open.
2. Stated explicitly that macrostates A and B differ in the coarse-grained $ZZ$-parity count (part of the coarse graining itself), so the relevant cell correlations are encoded directly in the macroprojector and macrostate A alone already guarantees redundant records for every state vector in it; also stated explicitly that on sector B the pointer coupling $\frac{1}{2}\sum_j g_j Z_S(Z_{j1}+Z_{j2})$ vanishes identically because $Z_{j1}+Z_{j2}=0$ on every `01` or `10` cell, so the example does not show that a condition beyond the macrostate is needed.
3. Extended `check.py` to assert directly that $Z_{j1}+Z_{j2}=0$ on every `01`/`10` cell of sector B while $Z_{j1}-Z_{j2}=0$ on every `00`/`11` cell of sector A, and re-ran `check.py` on a remote CPU under strict warnings (`-I -W error`), saving the exact output to `check_output.txt`.
4. Re-verified both cited references (`arXiv:2405.03418`, `arXiv:2410.16860`) directly.
