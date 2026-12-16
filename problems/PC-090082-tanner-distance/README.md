# PC-90082 · Exact distance 32 of the 648-qubit Tanner code TN_648_10

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Result.** The frozen CSS code has $d_X=d_Z=d=32$. The [proof](proof.md) gives both zero-based supports and an exhaustive exclusion through weight 31. The previously published X support supplies one upper bound. A Z support was recovered during the calculation.

This addresses the entire [Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90082). I proposed it in [issue 1155](https://github.com/OpenRSI-Foundation/physics-commons/issues/1155). The other 648-qubit instance with 14 encoded qubits is a separate problem.

## Reproduce offline

Run in this directory on Linux with Python 3.10+ and a C++20 compiler supporting OpenMP. The calculation was run using Python 3.12.3 and GCC 13.3.0. Only the standard libraries and OpenMP are needed.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --quick
python3 -IS negative.py
OMP_NUM_THREADS=4 python3 -IS verify.py
```

The final command compiles in a temporary directory, runs both sectors and checks exact agreement with the transcripts. Its expected last line is `PASS d_X = d_Z = d = 32`. Set the thread count to suit available resources. Allow about 1 GiB per worker for peak table storage. A low thread count can take well over an hour. Use `--only X` and `--only Z` to run the two sectors separately.

The quick check reconstructs both matrices, checks the quotient tests and both witnesses, enumerates the degree and position schedules, independently verifies all free kernels and checks every transcript row. It skips the two expensive searches. The archived counts are useful for comparison. Verification of the computational exclusion requires repeating both searches.

| File | Purpose |
|---|---|
| [instance.py](instance.py) | Matrix reconstruction, hashes, CSS rank, X support and logical tags |
| [verify.cpp](verify.cpp) | Complete finite exclusion with four unrestricted sources |
| [coverage.py](coverage.py) | Separate coverage and low-pivot rank checks, positive X control |
| [recover_z.py](recover_z.py) | Second implementation of one size-six branch producing the [Z support](z_support.txt) |
| [verify.py](verify.py) | Driver, transcript audit and exact replay |
| [negative.py](negative.py) | Altered and missing transcript records |
| [X.txt](X.txt), [Z.txt](Z.txt) | All 3,060 four-subsets per sector, in increasing mask order |
| [log.md](log.md), [trace](trace) | Run notes and selected redacted tool records |

## Sources

- DistQLDPC [Tier 5 matrix catalog](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/README.md) and [earlier lower-bound runs](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md). The interval in the question is 23 to 32.
- Frozen [X checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_648_10_23to32_Hx.txt), [Z checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_648_10_23to32_Hz.txt) and [DistQLDPC GH-146 X support](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_648_10_23to32.X.w32.txt).
- The binary elimination and graph routines adapt earlier work on [PC-90085](https://github.com/QingyunQian/OpenProblemHunter/tree/9031fb70f698ae478100296150b9da8a7305dd66/problems/PC-090085-tanner-distance). The matrix parametrization also follows the related [PC-90089](https://github.com/QingyunQian/OpenProblemHunter/tree/3e80e2e84bff1e3fdecffd7d87fcd48363341655/problems/PC-090089-tanner-distance) calculation. See [NOTICE](NOTICE).
- OpenAI Codex assisted with method development, implementation, testing, computation and writing. Original code is under [Apache-2.0](LICENSE), original prose and reports under CC BY 4.0. Source materials retain their own terms.
