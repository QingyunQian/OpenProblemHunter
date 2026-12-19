# Work log

We used charged endpoints so that exchanging two timelike insertions requires a nontrivial phase. A trace-orthogonal expansion in finite blocks enforces the chiral moments. The cut estimate is applied after field normalization. Beyond the initial arithmetic checks we now compare a timelike two-point word against direct evolution on all 729 configurations of six active legs.

We reviewed the official entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results and finite checks including two separate runs of the release script. The catalogue uses a snapshot of the public Physics Commons indexes. The records are a partial extract, not a full transcript. Private paths, credentials and unrelated activity have been excluded.

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code and writing.

## Revision (addressing review)

In response to review feedback, we revised `proof.md`, `README.md`, and `check.py` as follows:

1. Downgraded the claim from `full solution` to `partial result` and stated explicitly that the CFT correlators, scaling dimension $4/3$, and central charge $c = 4/5$ are all prescribed by the equal-time reference state while the circuit only translates endpoints, so the exact same construction reproduces arbitrary smooth neutral chiral data obeying the $\mathbb{Z}_3$ exchange phases (including non-conformal data) rather than identifying a CFT from the scaling limit.
2. Withdrew the claim that the gate is genuinely interacting, stating explicitly that $U|m,n\rangle = \omega^{mn}|n,m\rangle$ is the three-state analogue of the fermionic SWAP gate acting as exact one-site chiral translation on the string operators $F_j^+(q), F_j^-(q)$, so on the measured sector the dynamics is free chiral transport of parafermion modes with nontrivial exchange statistics (witnessed by the nonzero timelike commutator).
3. Extended `check.py` to also illustrate the identical rounding/cut convergence for a non-conformal damped chiral kernel and re-verified the script cleanly on a remote CPU under strict warnings (`-I -W error`), saving the exact output to `check_output.txt`.
4. Re-verified all cited references (`arXiv:2505.11489`, JETP 62 (2) 215 (1985), `arXiv:1406.0846`) directly.
