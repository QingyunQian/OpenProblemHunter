# Reproduction record for PC-3496

Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
L,var,var-log/(2pi),binary-single MI, L2 32 1.596463047347719 1.04487404696609 0.1320034167692733 1.0037900294940905
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.71825 8.26085] [0.87491 4.65849]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.80486 144.02798] [ 0.96771 94.30568]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [8.91980000e-01 2.05888735e+03] [9.93260000e-01 1.58470118e+03]
L,var,var-log/(2pi),binary-single MI, L2 64 1.706851436686386 1.0449446362284314 0.13821506767407776 1.0037413485949738
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.66561 8.47692] [0.84603 4.24311]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.74011 149.18257] [ 0.96064 82.60107]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [8.17040000e-01 2.15025259e+03] [9.91410000e-01 1.38734339e+03]
L,var,var-log/(2pi),binary-single MI, L2 128 1.8171894303452132 1.0449648298109326 0.14419685492509882 1.0037266507889067
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.6201  8.67202] [0.83392 3.61855]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.68445 153.98206] [ 0.95403 72.88828]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [7.50660000e-01 2.24292357e+03] [9.89370000e-01 1.22500675e+03]
L,var,var-log/(2pi),binary-single MI, L2 256 1.9275129114084262 1.0449705107978198 0.14996571408710813 1.0037223448851962
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.5804  8.84743] [0.81358 3.23117]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.63645 158.34928] [ 0.94683 64.91929]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [6.93520000e-01 2.32954037e+03] [9.87310000e-01 1.08953663e+03]
L,var,var-log/(2pi),binary-single MI, L2 512 2.037832289627911 1.0449720889409786 0.15553561873986121 1.0037211105825161
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.54548 9.00555] [0.79338 2.93125]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.5947  162.31112] [ 0.94158 57.90936]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [6.44300000e-01 2.40898965e+03] [  0.98579 974.28314]
L,var,var-log/(2pi),binary-single MI, L2 1024 2.1481505236981797 1.0449725229349216 0.1609188749600473 1.003720762552958
K 4 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [0.51452 9.14869] [0.7749  2.64571]
K 16 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [  0.55809 165.91346] [ 0.93467 52.27426]
K 64 zero-mode continuous reduction, squared offdiag HS patch / mean scattered [6.01550000e-01 2.48167504e+03] [  0.98406 876.6735 ]
Gaussian sign benchmark 0.7 10 0.7654273210810004 0.7622278370604026
Gaussian sign benchmark 0.7 100 0.7625502859597664 0.7622278370604026
Gaussian sign benchmark 0.7 1000 0.7622601048539757 0.7622278370604026
Gaussian sign benchmark 1.4 10 0.4627497391174864 0.44488443439069664
Gaussian sign benchmark 1.4 100 0.44664805181670797 0.44488443439069664
Gaussian sign benchmark 1.4 1000 0.4450603758657701 0.44488443439069664
```

The sharp large-sample growth of the resolved-mode count, equality thresholds and rank tails outside the proved regimes remain open. Scattered designs are revealed.
