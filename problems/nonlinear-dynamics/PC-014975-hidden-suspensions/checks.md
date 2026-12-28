# Reproduction record for PC-14975

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
1 1 1
2 3 1
3 4 1
4 7 1
5 11 2
6 18 2
7 29 4
8 47 5
9 76 8
10 123 11
11 199 18
12 322 25
13 521 40
14 843 58
15 1364 90
16 2207 135
2500 positive-axis blend checks
```

The growth and layer estimates use hyperbolicity and mixing. No common numerical exponent is assumed for general flows and pointwise negative divergence is not imposed.
