# PC-5226 · A missing orbital and nonzero mixed response in the Laughlin level-two doublet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5226) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the gε matrix element between the COM double excitation and relative quadrupole I obtain an exact radial curvature kernel and a selection rule at every N. Orbital 2N−1 contributes exactly zero. At N=3 the coefficient of orbital 6 is strictly negative, giving a nonzero response for some smooth bumps in any edge annulus. I provide the full exact profiles for N=2 through 5.

The two-state frame is fixed by COM occupation. A double commutator and a reduced-resolvent formula give independent evaluations. With specified current matching and susceptibility convergence, the limiting cubic coefficient reduces to a linear functional of one angular transition density. The fixed-profile thermodynamic susceptibility is still open.

## Reproduction

Run `python3 -B verify.py` with Python 3.8 or newer. Compare with [the exact output](trace/check.txt). All tests remain enabled with `-O`. Integer elimination, exact fractions and an integer square root are sufficient. The signed integer rows use the positive square root of the listed scale squared. See (2) in [the proof](proof.md) for arbitrary radial profiles.

The finite-size identities and sign theorem are unconditional in the projected disk model. The continuum reduction is conditional. The finite-size matrix element alone does not decide the thermodynamic coefficient.

## Sources

[Fern, Bondesan and Simon](https://arxiv.org/abs/1805.04108), [nonlinear trapped edge dynamics](https://arxiv.org/abs/2203.02539), [source collection linked by PC-5226](https://arxiv.org/abs/2107.00437).
