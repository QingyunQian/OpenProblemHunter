# Weight-four CSS checks with linear support families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial result for [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155). If a qubit CSS code with $k>0$ admits X and Z check lists of weight at most four, each with pairwise intersections of size at most one within the list, then $d=O(\sqrt n)$.

This removes the per-row limit on heavy sites from [#12175](https://github.com/OpenRSI-Foundation/physics-commons/issues/12175). In particular a Z row can now contain four qubits of X incidence three and the analogous event may occur simultaneously on the other side. The same argument gives a sufficient condition for Pauli lists with at most two axes at each site. The general question allows repeated same-type overlaps and arbitrary local Pauli labels. It remains open here.

## Guide

1. [Proof and Pauli corollary](proof.md). Two shorter check lists give different graphs. We control branching in both and use bounded blocks for the distance.
2. [Shortest paths](windows.md). Repetition propagates in two orientations. We account for the possibility that a row through four heavy sites disappears in the second shortening.
3. [Four heavy sites on one row](cliques.md). Project the X labels onto the path, use three strings of labels to control the number of nonalternating steps, then restore the labels lost in projection. A binary recurrence forces each additional label to use too many sites if it occurs deep in an alternating interval.

The proof is analytical. The earlier results used are the [E path estimate](https://github.com/QingyunQian/OpenProblemHunter/blob/21fd12832b4a0da23e17971f5acb18fb913ad522/problems/quantum-information/PC-090155-geodesics/path.md), the [string argument](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/motion.md) and the [unit-cost case of the block estimate](https://github.com/QingyunQian/OpenProblemHunter/blob/8291fe23200f32e77e0b3da3e3e5d4fd27d2d45f/problems/quantum-information/PC-090155-branching/weighted.md). The last estimate builds on the method of [Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425). See also [#12160](https://github.com/OpenRSI-Foundation/physics-commons/issues/12160) for a complementary condition allowing arbitrary same-type overlaps and requiring smaller incidence at most two at each site.

## Optional tests

Run `python3 -IB -Werror check.py` with Python 3.10 or later and compare [checked.txt](checked.txt). The [program](check.py) uses only the standard library. It tests selected sublists of a simplex incidence example, two periodic strips, finite words of matchings, and a single coordinate of the recurrence with a four-site budget. The counts of lists include repeated or equivalent codes. The tests neither certify the theorem nor check all possible paths or stabilizers.

See [work log](log.md) and [dated records](trace/README.md).
