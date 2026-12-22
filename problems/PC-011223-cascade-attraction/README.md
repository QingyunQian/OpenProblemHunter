# PC-11223 · What a cascade shift can and cannot attract

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11223) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Sink response](response.txt) · [Main runs](production.txt) · [Validation runs](sinkruns.txt) · [Simulation](cascade.cpp) · [Law and tilt checks](verify.py) · [Flux and sink checks](boundary.py)

The analytic answer separates the unrestricted probability map from attraction of a physically selected law. The numerical part tests the latter in the original nonlinear model at finite resolution. It does not claim a proof of uniqueness of an infinite stochastic cascade.

The files in data/ and sinks/ are per-trajectory statistics. Columns are shell, count, time step, maximum dimensionless step over the path, a sampled injection minus dissipation diagnostic, mean absolute amplitude, clock-weighted negative fraction, nine CDF values, and 64 normalized joint probabilities in row-major order. The imbalance diagnostic samples the state one step after the histogram. Parameters appear in the driver scripts and the logs. Use GCC 13, Python 3.12 and NumPy 2.4.3.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -Bu verify.py
python3 -Bu boundary.py
```

To regenerate from seeds in a clean directory run these commands before those checks. The worker counts can be reduced.

```sh
g++ -O3 -Wall -std=c++17 cascade.cpp -o cascade
python3 -Bu run.py 27
python3 -Bu sinks.py 24
```

Text and data CC BY 4.0. Code Apache-2.0.

Partial progress. The deterministic alternating mode and the analysis of convergence from two boundaries precede this work. The [comparison](proof.md#3-the-other-boundary-has-an-alternating-response) isolates the stochastic transfer corrections and history-tilt criterion. Tail triviality and the weighted boundary condition for the actual inertial-range laws remain unproved.
