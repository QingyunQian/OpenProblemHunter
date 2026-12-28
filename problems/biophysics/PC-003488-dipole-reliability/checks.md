# Reproduction record for PC-3488

Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
2 5 50 mean scaled stiffness [6.384  1.4231 0.5767 0.5916 0.6403 0.654  0.6572 0.6579] reliability [10.6805 11.652  23.4428 26.6596 25.3131 24.9757 24.8978 24.8807] last three slope -0.0008277867294782134
2 8 40 mean scaled stiffness [6.3605 1.4102 0.5424 0.5253 0.5712 0.5857 0.5892 0.5899] reliability [10.1298 10.8918 20.3567 19.8173 19.4419 19.3793 19.3622 19.358 ] last three slope -0.0002391774708970743
3 3 28 mean scaled stiffness [11.6663  2.5681  0.9798  0.9564  1.0411  1.0663  1.0722  1.0735] reliability [12.0771 12.7686 34.7538 36.4554 36.0195 35.8598 35.8053 35.7915] last three slope -0.0004141081448292076
3 4 20 mean scaled stiffness [11.5114  2.5293  0.9127  0.745   0.8168  0.8459  0.8532  0.8549] reliability [15.4745 16.3287 40.7557 56.2112 51.6585 50.5378 50.2581 50.1949] last three slope -0.0014783406273105966
```

This is a fixed-network constitutive result. Geometric buckling and the infinite-system-first limit remain open.
