# Work log

We first tested periodicity of the transfer over finite fields. Since many shifts survived even in a fragile model, we paired them with all local logicals and added a local stabilizer generation check. We tested binary and ternary periodicities and finite cubic-code ranks.

We reviewed the official entry and searched GitHub submissions including closed issues. The [selected command records](trace/commands.jsonl) contain the initial catalogue query, search results and finite checks including two separate runs of the release script. The catalogue uses a snapshot of the public Physics Commons indexes. The records are a partial extract, not a full transcript. Private paths, credentials and unrelated activity have been excluded.

OpenAI GPT-6 (Codex) assisted with initial research, derivations, code and writing.

## Revision (addressing review)

In response to review feedback, we revised `proof.md`, `README.md`, and `check.py` as follows:

1. Directly opened and verified the sources of Bravyi–Hastings–Michalakis (`arXiv:1001.0344`, TQO-1 and TQO-2 definitions and stability theorem), Haah (`arXiv:1204.1063`, Section "Topological order", Lemma `lem:local-tqo=exact`, Proposition `prop:exact-sequence`, and Example "Cubic Code"), and Gromov (`arXiv:1812.05104`).
2. Downgraded the claim from `full solution` to `partial result` and stated explicitly in `proof.md` and `README.md` that the argument works on a chosen commuting clock or Pauli lattice representative and assumes rather than constructs a uniformly gapped local path from the Higgsed multipole effective theory to that representative, leaving the field-theoretic link open.
3. Explicitly cited and compared with the known TQO-1/TQO-2 stability condition (`arXiv:1001.0344`) and Haah's exactness criterion (`arXiv:1204.1063`), explicitly noting that Haah already settles the 3D cubic code (kept here solely as a benchmark) and clarifying precisely what the periodic multipole-shift symplectic rank formula $k_{\mathrm{invisible}}(r) = (\dim L - u - z)/2$ and prime-clock triangular calculations contribute.
4. Extended `check.py` to directly verify $\dim S$, $\dim L = 2(L-1)$, $u = z = L-1$, and $k_{\mathrm{invisible}}(1) = 0$ on the full $L^2$-site binary triangular stabilizer space for $L \in \{3, 7\}$, and re-ran `check.py` on a remote CPU under strict warnings (`-I -W error`), saving the exact output to `check_output.txt`.
