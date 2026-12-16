# PC-90121 · Faster control schedules for three Rydberg GHZ transfers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Pulse arrays](submission/submission.json) · [Benchmark verdict](check_output.txt) · [Independent replay](independent.txt) · [Method](method.md) · [Work log](log.md) · [Development record](trace/events.md)

The unmodified [benchmark](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e) from [Demetrio Belenky's #1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229) accepts all three schedules with the duration targets enforced. In units of inverse maximum Rabi frequency the total falls from **67.463151 to 55.449784**, a reduction of 17.81% against the supplied challenger.

| Atoms | Segments | Challenger time | New time | Nominal fidelity | Required nominal |
|---|---:|---:|---:|---:|---:|
| 4 | 24 | 7.961272 | 7.943507 | 0.99991663 | 0.9999 |
| 6 | 36 | 19.193994 | 14.801481 | 0.99959093 | 0.9995 |
| 8 | 48 | 40.307885 | 32.704796 | 0.99910418 | 0.9990 |

At eight atoms the two endpoint fidelities at amplitude scales 0.98 and 1.02 are 0.995904145114 and 0.996471264573. Their mean **0.996187704843** clears 0.995. The robustness condition concerns that mean. No continuous uncertainty interval or optimality claim is made. These are constructive upper bounds on minimum times.

## Benchmark replay

Use the [pinned reference tree](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e) with NumPy and SciPy. From its root, substitute the path to the linked JSON file.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum -c SHA256SUMS
python3 -m src.check --target challenger_submission.json
python3 -m src.check --target /path/to/submission/submission.json
python3 -m unittest discover -s tests -v
```

The schedule file has SHA-256 `11229d745195accca687c200b4f64cf51f51bb2ca204cf47b79df318576a412c`.

## Independent replay

From this problem directory run `python3 verify_all.py` with NumPy and SciPy. This second implementation constructs the full computational-basis Hamiltonian from bit flips and applies its exponential to the state using sparse matrix actions. It imports no benchmark source. The check includes individual amplitude errors, duration improvements, bounds and norm conservation. The independent output is numerical, subject to floating-point rounding.

## Attribution

The problem, initial challenger and benchmark operators used during search are due to Demetrio Belenky. The eight-atom search starts from his challenge schedule. Four- and six-atom results start from new smooth ramps. The upstream [Apache 2.0 license](LICENSE) is retained. The repository's usual CC BY 4.0 terms apply to original text and data. No unchanged challenger is submitted.
