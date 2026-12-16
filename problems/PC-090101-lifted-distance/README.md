# PC-90101 · Exact distance 38 of the [[864,8]] lifted Tanner code, case 7

**Update.** The [exact proof and replay](exact/README.md) establish $d_X=d_Z=d=38$. The [two explicit supports](exact/witness.txt) attain this value. The [five-block exhaustion](exact/proof.md) excludes every lighter logical in both sectors. Run `OMP_NUM_THREADS=4 python3 -IS exact/verify.py` for both searches.

## Earlier interval and reproduction

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Partial result.** For the fixed [case 7 instance](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186), the distance belongs to $\{34,36,38\}$. The physical [weight-38 Z support](witness.txt) improves the listed upper bound of 40. The [proof](proof.md) gives the coordinate convention and the exhaustive exclusion through weight 32 in both sectors. All zero-syndrome words have even weight. The exact distance remains open.

## Reproduce

Use Python 3.10 or newer on Linux and GCC with C++20 and OpenMP for the full run. No Python packages are required. Run from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --quick
python3 -IS verify.py --records
OMP_NUM_THREADS=2 python3 -IS verify.py --save raw > fresh.txt
cmp fresh.txt check_output.txt
```

Quick mode independently constructs the matrices in two ways and checks all 38 support indices, the syndrome, rank increase, a [dual separator](separator.txt) meeting the witness only at qubit 468, four negative controls and evenness. It checks the logical tests, orbits, coverage and full free kernels. Records mode decodes the two zlib-compressed, base64-encoded ASCII transcripts in [trace](trace) and checks every system index, mask, nullity, probe count, affine-family count identity, zero-hit field and sentinel. The full run additionally compiles [verify.cpp](verify.cpp) and repeats both exhaustive searches and compares both outputs with the archived records byte for byte. Only the full search certifies the lower bound of 34.

[check_output.txt](check_output.txt) contains exact tallies and the SHA-256 of both deterministic transcripts. The optional `--save raw` writes their full rows locally. Each row contains the sector, index, mask, free nullity, seven blocks of counters for sizes four through ten, and a sentinel 33 for no hit through 32. The six counters give inserts, probes, completed affine families with nonzero tag, assignments in those families, hits through 32 and hits at 33. Sizes six and seven reuse the same singleton table. Multiplicity across schedules is included. The full driver prints its verdict and progress to stderr. The archive contains the separately run, checked sector transcripts, whose deterministic counters are compared on replay.

## Source audit

The fixed [table entry](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276) uses the second permutation `[1,2,6,5,4,3]`. The [translation constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158) determines the rows. The scripts implement these formulas directly in Python. To check the two pinned Julia source files and the case-specific parameters, run the optional command below on local copies of those files.

```sh
python3 -IS check_source.py test_lifted_quantum_tanner_table2.jl lifted_quantum_tanner.jl
```

- Mian et al., [Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/html/2608.12509v1), Tables 3, 10 and 11. The case-specific reference bounds $d_X\le42$ and $d_Z\le40$ appear directly in the frozen entry.
- The method builds on [prior cases 5 and 6](https://github.com/QingyunQian/OpenProblemHunter/tree/76e0fe309a08119de7e3f858adec413ace664d7f/problems/PC-090105-PC-090106-lifted-distance). This calculation uses case 7's different check matrices, an order-three translation, a new degree cover and an independently tested witness.
- [Selected development records](trace/events.md) include the discovery search, first witness, intermediate computational attempts, source check and validation. OpenAI Codex assisted with source analysis, algorithm design, programming, verification and writing.
- See [NOTICE](NOTICE) and [LICENSE](LICENSE). Original code is under Apache-2.0 and original text and data under CC BY 4.0.
