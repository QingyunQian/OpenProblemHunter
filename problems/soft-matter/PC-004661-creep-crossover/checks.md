# Reproduction record for PC-4661

Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
homogeneous exponent, front exponent, crossover power 1.9390243902439024 1.1990243902439024 1.3513513513513513
continuum
[1.20018 1.1991  1.19903 1.19902 1.19902 1.19902 1.19902]
64 regular quantiles
[1.59772 1.90909 1.93852 1.93902 1.93902 1.93902 1.93902]
64 one critical slice, expected
[1.61566 1.84112 1.91856 1.9352  1.93832 1.9389  1.939  ]
4096 regular quantiles
[1.20842 1.24271 1.41749 1.82188 1.93568 1.93898 1.93902]
4096 one critical slice, expected
[1.21641 1.27887 1.48282 1.7597  1.89662 1.93084 1.93752]
262144 regular quantiles
[1.20031 1.19981 1.20294 1.22008 1.30723 1.65018 1.91958]
262144 one critical slice, expected
[1.20044 1.20053 1.2068  1.2394  1.3716  1.6465  1.85552]
offset, mobile fraction, 90% time in scaled units 0.001 1.0 4094.194462356332
offset, mobile fraction, 90% time in scaled units 0.0005 0.8553615960099751 6311.862082738253
```

The model predicts an independent test of the local deficit law. Whether that law holds in the referenced glasses is open.
