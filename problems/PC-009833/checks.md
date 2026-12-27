# Independent checks and limitations

`python3 verify.py` checks the Choi and percolation margins with rational arithmetic. For damping strengths 1/2, 1/10 and 1/100 the respective sufficient slab lengths are 34, 200 and 2072. These very conservative bounds establish asymptotic sampling regimes. The certificate tests the inequalities, not a sampling implementation.

The distribution and matching repetition count depend on the chosen constant damping. Uniform Haar gates and a potential hardness transition are not settled.
