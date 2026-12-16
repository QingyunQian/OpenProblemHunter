# PC-90101 · Exact distance 38 of the [[864,8]] lifted Tanner code, case 7

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Both sector distances are 38.** [Two weight-38 logicals](witness.txt) attain the bound. The [proof](proof.md) covers both sectors through 36 using a five-block elimination, an order-three translation, exterior matching and a search of every remaining affine family. Both parity-check row spaces contain the all-ones vector, excluding odd weights. The [earlier interval](https://github.com/QingyunQian/OpenProblemHunter/tree/32be675569d22466fe1d6eb590a6b8e06bceafde/problems/PC-090101-lifted-distance) was 34 to 38.

## Offline verification

Run in this folder on Linux with Python 3.10 or newer and GNU C++20 with OpenMP. No Python packages or downloads are needed. Keep assertions enabled. The driver compiles and writes temporary files outside the archive.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --mode audit
python3 -IS verify.py --mode positive
OMP_NUM_THREADS=4 python3 -IS verify.py
OMP_NUM_THREADS=4 python3 -IS verify.py --mode alternate
```

- **Audit** reconstructs the instance by rows and by endpoints, checks the two witnesses, ranks, parity, translations, degree schedules, all free kernels and transcript hashes. [Recorded output](check.txt).
- **Positive** changes the weight test to 38 for one selected system in each sector and checks the resulting supports against the matrices. It does not search all weight-38 words. [Recorded output](trace/control.txt).
- **Full** is the default. It repeats both exhaustive exclusions and compares their transcripts byte for byte to [X36.txt](X36.txt) and [Z36.txt](Z36.txt). Only a full exclusion establishes the lower bound. For a split replay add `--sector X` or `--sector Z`, running both commands to cover the instance.
- **Alternate** repeats the exclusions with a full 432-row solver, reversed insertion order within each block, a new fingerprint seed and a weaker recursive bound. It compares the two family counts at each stage. It shares the schedule and matching implementation. The order of the kernel basis changes, so the recursion counts can differ.

Each transcript line begins with the zero-based representative index, the free mask, the free nullity and the bitwise OR of kernel tags. The next eight triples in order correspond to zero through seven exterior blocks. A triple counts exact matches with a possible nonzero tag, families after the initial degree budget, and recursion nodes passing the fixed-bit bound. A counterexample would terminate the search with its support. Wall times go to stderr. No random sampling enters the proof.

## Sources and scope

- [Problem and verification requirements](https://github.com/OpenRSI-Foundation/physics-commons/issues/1186). This fixed instance is assessed by expert review. I proposed it and also submit the solution.
- Mian et al., [Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/abs/2608.12509). The [frozen case 7](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L247-L276) specifies the reference upper bounds 42 and 40. [Constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl). Both are reconstructed in Python. No native Julia run is claimed.
- For an optional source audit, run `python3 -IS check_source.py test_lifted_quantum_tanner_table2.jl lifted_quantum_tanner.jl` with the two original files from commit `71058f87fc91c0d1f16e8932769a990b3e5609ef`. This checks both byte hashes and compares the case parameters. [Result](trace/source.txt).
- The [previous case 7 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743) and the author's [cases 5 and 6](https://github.com/QingyunQian/OpenProblemHunter/tree/76e0fe309a08119de7e3f858adec413ace664d7f/problems/PC-090105-PC-090106-lifted-distance) give the earlier four-block method. The [work log](log.md) and [selected redacted records](trace/events.md) describe the new search. OpenAI Codex assisted with analysis, software, calculations, verification and writing.
- Original code under Apache-2.0. Original text and data under CC BY 4.0. See [NOTICE](NOTICE) and [LICENSE](LICENSE).
