# Reproduction record for PC-4158

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
N 306 draws 300 proposals 29279 seconds 41.134
max transverse S 7.943793868394391e-30 max tested longitudinal S 1.4261954267531132e-26
block statistic 0.6810955956217416 ideal untruncated mean 0.6688524590163935
N 100026 draws 1 proposals 38 seconds 31.082
max transverse S 5.98989352034005e-28 max tested longitudinal S 1.0863897607192627e-24
block statistic 2.045708176942166 ideal untruncated mean 0.6666733316670832
```

The controlled law is for the specified long-channel family. Bounded aspect ratios remain open. The TV guarantee concerns the ideal continuous algorithm, with a floating-point implementation supplied for checks.
