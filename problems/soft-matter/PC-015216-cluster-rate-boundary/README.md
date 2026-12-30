# PC-15216 · An area-scaling test and an explicit kinetic boundary between living clusters and one aggregate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stationary finite clusters versus collapse to a single aggregate in fuel-driven Au-Pt Janus colloids](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/)

**Partial result**

For a reversible cluster exchange model, a measured split-to-encounter ratio of the form a[(i+j)/(ij)]^b predicts a transition at number density aζ(b−1) for b>2. Above it the largest cluster fraction tends to 1−aζ(b−1)/density. An exact finite-area calculation shows how a majority-cluster diagnostic can fail even on the condensed side.

A conditional theory for well-mixed cluster kinetics. The rate-ratio law needs to be tested on Janus swimmers. No claim that the experimental sample satisfies detailed balance or lies on a particular side.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/)

[Janus observations](https://arxiv.org/pdf/1202.6264), [phoretic clustering mechanisms](https://arxiv.org/pdf/1403.4063), [random-partition framework](https://arxiv.org/abs/1401.1442).
