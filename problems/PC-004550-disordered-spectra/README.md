# PC-4550 · Which energy-level statistics transfer between disordered chains?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4550) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Partial progress. The matched data use a mixture of two widths per model, with iid site fields conditional on the width for H and F. The fixed-width holdouts evaluate an H-trained affine predictor at their own empirical means. The exact obstruction allows correlated fields. Fixed-width iid universality remains open.

[Final estimates](results.txt) · [Full diagonalizations](production.txt) · [Fixed-disorder holdouts](holdout-log.txt) · [Pilot](pilot.txt) · [Intermediate estimates](interim.txt)

## Reproduction

Use Python 3.12, NumPy 2.4.3 and SciPy 1.17.1. The fast path reads the losslessly saved realization-level observables in [observations.npz](observations.npz) and [validation.npz](validation.npz). The NumPy array keys identify model, size and disorder amplitude. Columns are given in [analysis.py](analysis.py). The input column R1sq is a square, transformed to the sample-to-sample standard deviation in the matched output. The output R8inner uses its own matching weight. The R1inner auxiliary column is the inner mean with the original outer weight.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -Bu verify.py
python3 -Bu analysis.py
python3 -Bu holdout.py
```

For the full calculation in a fresh directory with these sources, replace the last two lines with the following. Set the process counts to match available cores. Each worker uses one BLAS thread. Full spectra are generated in raw/ and independent/ and the per-realization summaries are rebuilt.

```sh
python3 -Bu chains.py 18 pilot
python3 -Bu chains.py 24 batches.txt
python3 -Bu chains.py 7 holdout.txt
python3 -Bu analysis.py --raw
python3 -Bu holdout.py --raw
```

Each batch line contains seed, model, length, width, realization count and destination. The seed derivation includes the realization index. No spectral files are needed to regenerate the data. Text and data CC BY 4.0, code Apache-2.0.

Section 4 strengthens the obstruction. All proper subsets of fields can have the same joint law as under a fixed iid uniform box, yet a pair of adjacent ratios has a different joint law. The second input uses ten-site correlations.
