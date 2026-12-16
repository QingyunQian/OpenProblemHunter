# Selected redacted development events

16 December 2026 UTC. Surrounding reads are grouped by stage. Private paths and network settings are omitted.

| UTC | Activity | Evidence |
|---|---|---|
| 17:06–17:08 | Read the accepted proposal, checked the number and benchmark name for duplicates, obtained the source archive at revision f489573 and verified SHA256SUMS. Replayed the challenger. | [Hashes](clean-hashes.log), [reference output](reference.log), [four tests](tests.log) |
| 17:08–17:13 | Ran the damped residual optimizer separately from each supplied challenger tier. | [Program](shoot.py), [four atoms](opt1.log), [six atoms](opt2.log), [eight atoms](opt3.log) |
| 17:10–17:14 | Tried independent smooth ramps starting at durations [7](r7.log), [8](r8.log), [14](r14.log), [16](r16.log), [26](r26.log), [31](r31.log). | [Restart program](restart.py). The last two did not yield qualifying schedules. |
| 17:13–17:14 | Selected the shortest eligible arrays, propagated the full computational space and unpacked a new benchmark tree to run the original checker with targets enforced. | [Selection](choice.log), [benchmark verdict](../check_output.txt), [independent results](../independent.txt) |
| 17:14–17:15 | Compared the terminal-state Jacobian with directional central differences. | [Program](directions.py), [error output](directions.log) |

To repeat the optional search, copy this directory to a scratch folder and put the pinned benchmark root in its `task` subdirectory. The original runs used NumPy 2.4.3 and SciPy 1.17.1. Floating-point optimizer paths can vary. Use the published arrays for verification.

```sh
export PYTHONPATH="$PWD/task"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 shoot.py 1 140
python3 shoot.py 2 170
python3 shoot.py 3 165
python3 restart.py 1 7 160
python3 restart.py 1 8 140
python3 restart.py 2 14 180
python3 restart.py 2 16 180
python3 restart.py 3 26 104
python3 restart.py 3 31 100
python3 choose.py submission.json
python3 directions.py
```
