# PC-13173 · Arctic circle and bulk Gibbs limits for fully symmetric lozenge tilings

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13173) · [Proof with references](proof.md) · [Work log](log.md) · [Redacted execution excerpts](trace/commands.jsonl)

The bulk boundary is the circle inscribed in the unit-side hexagon. The proof gives simultaneous exact freezing on exterior compact sets and the ordinary liquid Gibbs law off the symmetry axes. For finitely many liquid points with distinct dihedral orbits it gives a product limit.

The conjectured curve, the symmetry heuristic, an announced limit shape and one free-boundary fluctuation theorem all precede this work. The proof uses the last of these to compare an entire sector to a translated ordinary tiling. It does not assert a new edge fluctuation law.

### Reproduce the indexing check

Run `python3 -O check.py` with Python 3.9 or later. The script has no dependencies. Compare with [expected output](check_output.txt). There is no official checking program.

Each row lists the order n, the total number of symmetric tilings, and counts for the first gap at positions 1 through n. The code uses two independent descriptions.

- A row transfer enforces only the triangular-lattice height inequalities and the mirror data. The recorded statistic is the first positive diagonal height index minus one.
- A matching recursion uses the graph of order n−1 in Ayyer–Chhita–Johansson. Forcing longer and longer initial runs of red edges and differencing the resulting counts gives the first-gap distribution.

The totals also match the Andrews product. The calculation checks a finite indexing identity for small orders. The asymptotic result follows from the proof.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
