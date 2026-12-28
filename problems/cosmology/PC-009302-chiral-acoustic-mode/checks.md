# Reproduction record for PC-9302

Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
36 0 0.0575 rate, peak v, T std, u, rms B, predicted B, inv err 0.019999999999999997 9.459753074477228e-17 2.220446049250313e-16 0.040008011278395074 0.04032717709481599 0.040327177951576317 4.580780199603396e-13
36 0.02 0.0575 rate, peak v, T std, u, rms B, predicted B, inv err 0.019991997599199715 0.010986044126059564 1.1102230246251565e-16 0.03999601247238763 0.04033908391907926 0.04033908478209587 2.8532731732866523e-13
36 0.05 0.0575 rate, peak v, T std, u, rms B, predicted B, inv err 0.01994990605425959 0.02750299183653031 1.6131166563777087e-16 0.03993329301514256 0.04040173148138006 0.04040173237765462 1.3546525012841926e-12
60 0.05 0.02875 rate, peak v, T std, u, rms B, predicted B, inv err 0.019949906054259288 0.02897593264390063 2.673771110915334e-16 0.03993329301409897 0.040401731481147236 0.04040173237765461 1.936228954946273e-13
```

The prediction is for the specified longitudinal acoustic sector in the MHD approximation. Matching integrated chirality and energy instead gives identical amplitudes on the same final branch. No universality across thermal spectra is claimed.
