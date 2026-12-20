# PC-3294 · Two-electron helium with a fluctuating Maxwell source

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3294) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

![Free and delayed radiation](radiation.png)

Use a compute server with Python 3.12, NumPy, SciPy and Matplotlib. Run the files in this order.

```sh
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
python3 -B atom.py
python3 -B verify.py
python3 -B ensemble.py
python3 -B figure.py
```

The first program solves correlated singlets from the two-electron Coulomb Hamiltonian, including both lower E1 branches. The second computes the same atomic inputs from source, propagates the Maxwell envelopes and electronic populations and writes [history.csv](history.csv). The third checks the unreduced phase ensemble. The last regenerates the figure. The logs include wrapper-generated timestamps. CSV populations are dimensionless. The escaped and transit fields give energy in units of the respective line energy. No fitted atomic data are loaded.

[Electronic convergence](atom.txt) · [Phase ensemble](ensemble.txt) · [History](history.csv)

Text and data are CC BY 4.0. Code is Apache-2.0.
