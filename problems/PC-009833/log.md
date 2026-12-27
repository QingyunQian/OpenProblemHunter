# Work log for PC-9833

The amplitude-damping fixed point is pure. Repeating a flip before damping gives a mixed stationary state and a strictly positive replacement margin. Pairing consecutive matchings into constant slabs then reduces the geometry to degree four.

`python3 verify.py` checks the Choi and percolation margins with rational arithmetic. For damping strengths 1/2, 1/10 and 1/100 the respective sufficient slab lengths are 34, 200 and 2072. These very conservative bounds establish asymptotic sampling regimes. The certificate tests the inequalities, not a sampling implementation.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
