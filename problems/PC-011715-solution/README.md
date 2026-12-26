# [PC-11715 · Origin of isolated-orbit peaks in the level-indexed nodal-loop count](https://openrsi.foundation/openrsi-physics/commons/p/PC-011715/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Separating Weyl inversion, disk shells and intrinsic loop signals at the two ray lengths

**Claim** · full solution

Rank inversion inserts both families of boundary harmonics with sine amplitude 1/(2πj) in units of the mean loop weight. At every leg repeat and every even corner repeat it also inserts a coincident disk shell, often much larger. An exact signed-rank identity and three Fourier windows separate these effects from C, including substantial opposing contributions concentrated near directions (4,3) and (7,1).

The identities and the classification of shell coincidences hold for every repeat. Relative amplitude comparisons are numerical, with centered-weight and tie effects retained. A separate integer cell-graph implementation checks every required primitive weight in the lower window. The higher windows use the source’s empirical recurrence beyond that independent check. No exclusive attribution of a finite-window peak or full asymptotic trace formula is claimed.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. The optional graph cross-check uses C++17. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Aronovitch, Band, Fajman and Gnutzmann, §§2.2–2.5 and §3.2](https://arxiv.org/pdf/1110.1521) for the cell graph, empirical recurrence, proposed mechanism and the Fig. 3.4 window.

Text and data CC BY 4.0. Code Apache-2.0.
