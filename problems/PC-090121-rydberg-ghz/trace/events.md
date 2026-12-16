# Selected development record, PC-90121

The [earlier search record](https://github.com/QingyunQian/OpenProblemHunter/blob/701c16851fc9784e12e88fc13cc2b56f5cab2597/problems/PC-090121-rydberg-ghz/trace/events.md) documents the original ramp and challenger starts. OpenAI Codex (GPT-6) assisted with source checks, computation, implementation and drafting in both stages. This update groups related commands and omits local paths and account details. Dates and times are UTC on 16 December 2026.

| Stage | Work and evidence |
|---|---|
| 18:25–18:27 | Read [#1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229) and [#1729](https://github.com/OpenRSI-Foundation/physics-commons/issues/1729), retrieved the pinned sources and [old pulses](initial.json), then verified the original result with [the task checker](initial-check.log) and [independent propagation](initial-independent.log). |
| From 18:27 | Continued the terminal-residual search using [polish.py](polish.py) and [warm.py](warm.py). Logs give the iteration, total duration, nominal and robust losses, damping, duration penalty, robust weight and elapsed seconds. See [four atoms](warm1.log), [six atoms](warm2.log), [eight atoms with 16 segment splits](warm3plus.log). Only eight atoms use the endpoint objective. |
| From 18:28 | Rechecked [upstream SHA256SUMS](upstream-hashes.log), [the original challenger](challenger-check.log) and [all four upstream tests](upstream-tests.log). |
| Final selection | [Assembled](assemble.py) the shortest saved schedule of each run, [compared durations](selection.log), tested [Jacobian directions](check_derivative.py) with [finite differences](check_derivative.log), then verified the exported arrays with [dense exponentials](../check_output.txt) and [sparse exponential actions](../independent.txt). |

## Optional search replay

Copy this trace directory to a scratch location, enter that directory, then put the pinned [benchmark](https://github.com/radiatus-generis/rydberg-ghz-transfer/tree/f4895731b565c6f23c56ad9e67653943107b577e) in its p1 subdirectory. The runs used NumPy 2.3.5 and SciPy 1.17.0. Changes in floating-point libraries may alter search trajectories. Verify the published JSON directly for the reported result.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/p1"
mkdir -p p2/submission
cp initial.json p2/submission/submission.json
python3 warm.py 1 300
python3 warm.py 2 280
python3 warm.py 3 170 16
python3 assemble.py
python3 check_derivative.py
(cd p1 && python3 -m src.check --target ../submission.json)
```
