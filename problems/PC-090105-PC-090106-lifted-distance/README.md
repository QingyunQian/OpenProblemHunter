# PC-90105 and PC-90106 · Exact distances of two lifted Tanner codes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

| Problem | Entry in the frozen generator | Result | Physical supports |
|---|---|---|---|
| [PC-90105](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90105) | 5, [[864,8]] | $d_Z=d=31$ and $d_X\ge32$ | [Z of weight 31](proof.md#2-upper-bounds) |
| [PC-90106](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90106) | 6, [[864,16]] | $d_X=d_Z=d=32$ | [X and Z of weight 32](proof.md#2-upper-bounds) |

I proposed [entry 5](https://github.com/OpenRSI-Foundation/physics-commons/issues/1182) and [entry 6](https://github.com/OpenRSI-Foundation/physics-commons/issues/1183). They share a finite search method but use different local permutations, matrices, logical-label dimensions and transcripts.

- [Proof and exact qubit numbering](proof.md)
- [Matrix generator and logical tags](instance.py) · [Other matrix construction and coverage audit](coverage.py)
- [Search](verify.cpp) · [Reproduction driver](verify.py) · [Regression tests](negative.py)
- [Entry 5 X](5X.txt) · [Entry 5 Z](5Z.txt) · [Entry 6 X](6X.txt) · [Entry 6 Z](6Z.txt)
- [Calculation notes](log.md) · [Selected redacted activity](trace/activity.jsonl)

## Reproduce offline

Use Linux, Python 3.10 or newer and GCC supporting C++20 and OpenMP. The calculation used Python 3.12.3 and GCC 13.3.0. No additional Python packages are needed. From this directory run

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --quick
python3 -IS negative.py
OMP_NUM_THREADS=4 python3 -IS verify.py --case 5
OMP_NUM_THREADS=4 python3 -IS verify.py --case 6
```

The quick audit repeats both matrix constructions, the CSS and input checks, an independent free-block kernel calculation, branch coverage and checks of all 12,240 records including every supplied witness. The expensive enumeration requires the last two commands. Each compiles in a fresh directory, recomputes both sectors and compares the transcripts exactly. A full run with no case selector handles both cases in order. The number of worker threads is adjustable. Allow several hundred MiB per thread and tens of minutes at low thread counts.

The graph uses X-logical edges first, then Z-logical edges. A transcript row starts with the sector, system index in increasing mask order, four-source mask and free-kernel nullity. Seven groups of six counters correspond to sizes four through ten. Each reports table insertions, probes, active affine families, visited assignments, nontrivial occurrences through 31 and occurrences at 32. Sizes six and seven each report the shared singleton table size. The last group is followed by the best observed weight up to 32 and one corresponding physical support, or a bare sentinel 33. Repeated hits are possible. Only weights through 31 are fully covered.

## Optional source audit

To check the input against a local copy of the two [frozen Julia files](https://github.com/QuantumSavory/QuantumExpanders.jl/tree/71058f87fc91c0d1f16e8932769a990b3e5609ef), use

```sh
python3 -IS check_source.py test_lifted_quantum_tanner_table2.jl lifted_quantum_tanner.jl
```

The script verifies both SHA-256 values and compares the four local matrices, two lists of cycles, two permutations and fixed parameters for both entries. Julia is not required. The algebraic translation from the Julia definitions is detailed in the proof.

## Sources and attribution

- Mian et al., [Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/abs/2608.12509), Table 3. Upper estimates are 39/31 for entry 5 and 36/32 for entry 6, in X/Z order.
- QuantumSavory, [pinned cases](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L187-L246) and [constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl). [OSCAR permutation convention](https://docs.oscar-system.org/v1.4/Groups/permgroup/).
- Code adapted from [PC-90082](https://github.com/QingyunQian/OpenProblemHunter/tree/f22de2a1d5ac08306583568233ebddb60edf2a3a/problems/PC-090082-tanner-distance) and [PC-90103](https://github.com/QingyunQian/pc90103-tanner-distance/tree/24579f4a9229dc5b3446d167f0c72e796399e997). See [NOTICE](NOTICE).
- OpenAI Codex assisted with research, implementation, computation, proof and writing. Original code is released under [Apache-2.0](LICENSE) and original prose and reports under CC BY 4.0. Upstream materials retain their own terms.
