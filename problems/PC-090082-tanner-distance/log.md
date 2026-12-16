# Calculation log · 16 December 2026

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

1. I checked the question and DistQLDPC snapshot. The code of interest has ten logical qubits. The 648-qubit instance previously treated in PC-90089 has fourteen. Direct checks on the downloaded inputs gave ranks 319, CSS orthogonality and augmented rank 320 for the known X vector.
2. A direct search for simultaneous translations of the block endpoints found just the identity in this parametrization. The exclusion uses all four-subsets and relies on no translation. An initial check of candidate orientations found a free kernel with a nonzero tag in the opposite X orientation. The chosen orientations X-left and Z-right were checked exhaustively before using the zero-tag shortcut.
3. I tested the smallest eight masks, then ran both sectors through weight 31. The known X support occurs in the size-seven cover with free mask 49162. The Z transcript for mask 65698 had a boundary hit at size six. I reran that system separately, matched its transcript row, then recovered the full vector using a separate Python elimination and checked it against the frozen matrices.
4. The audit independently checked all free kernels, the covering schedules and all 6,120 system records. Thirty-two modified transcript tests were rejected. See [quick audit](trace/quick.txt), [negative tests](trace/negative.txt) and [one-system replay](trace/z_control.txt).
5. Both full searches were repeated from clean directories, exchanging the two CPU hosts. Each run used 28 OpenMP threads, Python 3.12.3 and GCC 13.3.0. Each repeat agreed byte for byte with the corresponding first-run transcript. See the [X replay](trace/X-replay.txt) and [Z replay](trace/Z-replay.txt).

[Selected redacted trajectory](trace/activity.jsonl) includes tool commands and actual outputs or excerpts. Commands are shown relative to the working directory. Credentials, private paths, machine identifiers, unrelated work and repeated progress queries are omitted. The linked records document AI-assisted work and do not represent an official checker verdict.
