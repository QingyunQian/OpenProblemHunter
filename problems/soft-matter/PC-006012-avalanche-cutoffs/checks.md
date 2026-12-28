# Reproduction record for PC-6012

Needs Python 3, NumPy and a C++17 compiler named g++. The driver builds in a temporary directory. Use one thread for BLAS. The reported simulation is seeded. Library-dependent random transforms and floating point arithmetic can affect paths.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
lattice,reset fraction 0 1.0
8 9000 cut and SE 8.26257 8.26257 0.12474 0.12474 nonpositive 0 post stress 0.50759
12 9000 cut and SE 11.19776 11.19776 0.16047 0.16047 nonpositive 0 post stress 0.52673
16 9000 cut and SE 14.12717 14.12717 0.15586 0.15586 nonpositive 0 post stress 0.53243
24 9448 cut and SE 20.99633 20.99519 0.26224 0.26239 nonpositive 0 post stress 0.53836
32 13975 cut and SE 28.07040 28.06892 0.47612 0.47578 nonpositive 0 post stress 0.54302
48 24465 cut and SE 42.05190 42.04957 0.38765 0.38727 nonpositive 0 post stress 0.54403
fit |slip|, signed from L=8,16,24 0.91715 0.99395 1.00169 0.91711 0.99390 1.00169
SE 0.00680 0.00521 0.02246 0.00681 0.00522 0.02245
lattice,reset fraction 0 0.6
8 9000 cut and SE 5.69763 5.69763 0.12835 0.12835 nonpositive 0 post stress 0.73099
12 9000 cut and SE 7.56033 7.56033 0.14148 0.14148 nonpositive 0 post stress 0.74109
16 9000 cut and SE 9.43298 9.43298 0.20651 0.20651 nonpositive 0 post stress 0.74337
24 15010 cut and SE 14.12495 14.12495 0.16941 0.16941 nonpositive 0 post stress 0.74665
32 22448 cut and SE 18.21353 18.21353 0.14310 0.14310 nonpositive 0 post stress 0.74853
48 38915 cut and SE 27.59931 27.59931 0.22723 0.22723 nonpositive 0 post stress 0.74988
fit |slip|, signed from L=8,16,24 0.88844 0.97121 0.97024 0.88844 0.97121 0.97024
SE 0.00992 0.02250 0.01574 0.00992 0.02250 0.01574
lattice,reset fraction 1 1.0
8 9000 cut and SE 9.08372 9.08372 0.17870 0.17870 nonpositive 0 post stress 0.51100
12 9000 cut and SE 11.90280 11.90123 0.11936 0.11957 nonpositive 0 post stress 0.53005
16 9000 cut and SE 14.43965 14.43954 0.11690 0.11691 nonpositive 0 post stress 0.53504
24 9715 cut and SE 20.99636 20.99539 0.33830 0.33754 nonpositive 0 post stress 0.54189
32 14507 cut and SE 27.91085 27.90997 0.35856 0.35912 nonpositive 0 post stress 0.54409
48 24972 cut and SE 41.73902 41.73867 0.18433 0.18458 nonpositive 1 post stress 0.54626
fit |slip|, signed from L=8,16,24 0.85778 0.96768 0.99134 0.85780 0.96768 0.99139
SE 0.00826 0.00743 0.02130 0.00828 0.00744 0.02127
lattice,reset fraction 1 0.6
8 9000 cut and SE 6.45097 6.45097 0.10072 0.10072 nonpositive 0 post stress 0.73418
12 9000 cut and SE 8.30275 8.30275 0.12563 0.12563 nonpositive 0 post stress 0.74541
16 9000 cut and SE 10.19112 10.19112 0.09955 0.09955 nonpositive 0 post stress 0.74822
24 15249 cut and SE 14.34917 14.34917 0.19383 0.19383 nonpositive 0 post stress 0.75074
32 22702 cut and SE 18.66390 18.66390 0.23610 0.23610 nonpositive 0 post stress 0.75146
48 39587 cut and SE 28.36657 28.36657 0.38981 0.38981 nonpositive 0 post stress 0.75235
fit |slip|, signed from L=8,16,24 0.82705 0.93065 0.98645 0.82705 0.93065 0.98645
SE 0.01534 0.01604 0.02159 0.01534 0.01604 0.02159
contrast 1 0 -0.02871 -0.02274 -0.03146 -0.02867 -0.02269 -0.03145 SE 0.01270 0.02470 0.03529 0.01271 0.02472 0.03529
contrast 3 2 -0.03073 -0.03702 -0.00488 -0.03075 -0.03703 -0.00494 SE 0.01556 0.01578 0.01787 0.01554 0.01578 0.01783
contrast 2 0 -0.05937 -0.02627 -0.01036 -0.05932 -0.02622 -0.01030 SE 0.01183 0.00947 0.03511 0.01185 0.00947 0.03507
contrast 3 1 -0.06139 -0.04056 0.01622 -0.06139 -0.04056 0.01622 SE 0.02142 0.02550 0.02641 0.02142 0.02550 0.02641
```

The small-window contrasts are compatible with a common exponent. Neither equality of the limiting exponents nor the full cross-model extrapolation is established.
