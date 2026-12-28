# Reproduction record for PC-15726

Python 3.9 or later, standard library. The checks cover both loading regimes, the kernel inequalities and an explicit trial-energy sequence.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
checks 1000 boson cap active 510
log2 N 3 upper/N^2 26.368494248 rescaled excess 39.412002529
log2 N 6 upper/N^2 15.775609194 rescaled excess 34.551218388
log2 N 12 upper/N^2 6.986262982 rescaled excess 33.945051927
log2 N 24 upper/N^2 0.692520796 rescaled excess 35.080332739
log2 N 48 upper/N^2 -1.361039868 rescaled excess 35.573793888
log2 N 96 upper/N^2 -1.499456655 rescaled excess 35.608675876
log2 N 192 upper/N^2 -1.499999992 rescaled excess 35.608813286
log2 N 240 upper/N^2 -1.500000000 rescaled excess 35.608886719
```

This answers the equilibrium question in a specified microscopic model. It does not decide the phase diagram of a gas with a stabilizing core or a metastability constraint.
