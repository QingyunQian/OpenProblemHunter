# PC-90121 · Faster control schedules for three Rydberg GHZ transfers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Pulse arrays](submission/submission.json) · [Benchmark verdict](check_output.txt) · [Independent replay](independent.txt) · [Method](method.md) · [Work log](log.md) · [Development record](trace/events.md)

The unmodified [benchmark](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e) from [Demetrio Belenky’s #1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229) accepts all three schedules with the duration targets enforced.

The schedules take **7.918096, 14.574709 and 30.281418**, totaling **52.774223** in units of inverse maximum Rabi frequency. Each tier improves on the challenger and on my [previous schedules](https://github.com/QingyunQian/OpenProblemHunter/tree/701c16851fc9784e12e88fc13cc2b56f5cab2597/problems/PC-090121-rydberg-ghz). The total falls by 21.77% against the original 67.463151 and by 4.83% against my earlier 55.449784.

| Atoms | Segments | Challenger time | Earlier time | Revised time | Nominal fidelity | Required nominal |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 24 | 7.961272 | 7.943507 | 7.918096 | 0.99990237 | 0.9999 |
| 6 | 36 | 19.193994 | 14.801481 | 14.574709 | 0.99951012 | 0.9995 |
| 8 | 64 | 40.307885 | 32.704796 | 30.281418 | 0.99900948 | 0.9990 |

At eight atoms, the independent full-space replay gives fidelities 0.995229729998 and 0.996203971446 at amplitude scales 0.98 and 1.02. Their mean **0.995716850722** clears the required 0.995. These schedules provide constructive upper bounds on minimum times. The two-point test does not certify a continuous error interval or hardware performance.

## Benchmark replay

Use the [pinned reference tree](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e) with NumPy and SciPy. From its root, substitute the path to the linked JSON file.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c SHA256SUMS
python3 -m src.check --target challenger_submission.json
python3 -m src.check --target /path/to/submission/submission.json
python3 -m unittest discover -s tests -v
```

The schedule file has SHA-256 `dbbc6f345edef94ae0ca9c9196ae211330035f58024e5d84f928916f9cf68d44`.

## Independent replay

From this problem directory run `python3 verify_all.py` with NumPy and SciPy. This second implementation constructs the full computational-basis Hamiltonian from bit flips and applies its exponential to the state using sparse matrix actions. It imports no benchmark source. The check includes individual amplitude errors, duration improvements, bounds and norm conservation. The independent output is numerical, subject to floating-point rounding.

## Attribution

The problem, initial challenger and benchmark operators used during search are due to Demetrio Belenky. The eight-atom search starts from his challenge schedule. Four- and six-atom results start from new smooth ramps. The upstream [Apache 2.0 license](LICENSE) is retained. The repository's usual CC BY 4.0 terms apply to original text and data. No unchanged challenger is submitted.
