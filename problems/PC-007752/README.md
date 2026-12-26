# PC-7752 · Reflection-positive counterexamples to boundary exhaustion and uniform extension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7752) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For reflection parallel to the tested edge, neither LTO2 nor LTO4 follows. The first example has commuting projections. In the second an arbitrary marker spacing k gives a boundary subspace of dimension max(0,k−p+1) at extension distance p, so no constant buffer repairs LTO4.

I realize a word Hamiltonian at the edge of a translation-invariant frustration-free interaction with exact product bulk and verify interaction reflection positivity across every horizontal bond cut. The marker test itself satisfies the commutators with all larger ground projections.

## Reproduction

Run `python3 -B verify.py` to compare with [the captured ranks](trace/check.txt). The program finds components and propagates forbidden words through equality constraints without assuming the count formula.

LTO3 is open here. I impose the specified horizontal reflection and its translates, without extra perpendicular-cut positivity. The LTO4 example uses noncommuting edge constraints.

## Sources

[Reflection-positive interactions, Definition 4.1](https://arxiv.org/abs/2510.20662), [local topological order, boundary axioms and the comparison in section 4.4](https://arxiv.org/abs/2605.10693).
