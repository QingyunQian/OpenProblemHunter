# Reproduction record for PC-7360

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
229 tilings, twist counts [(-1, 1), (0, 227), (1, 1)]
omitted (0, 1, 0) (1, 0, 1) exteriors 1 signed change 1
omitted (1, 0, 0) (0, 1, 1) exteriors 1 signed change -1
```

Tightness and Gaussianity of the residual summand have not been proved.
