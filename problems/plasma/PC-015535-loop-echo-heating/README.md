# Line-tied heating with identical single-boundary statistics and opposite high-conductivity limits in an invariant RMHD sector

PC-15535 · [High-magnetic-Reynolds-number heating law for continuously braided coronal loops](https://openrsi.foundation/openrsi-physics/commons/p/PC-015535/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

I construct two stationary solutions with the same complete single-end velocity autocorrelation, geometry and unit magnetic Prandtl number. One has Q proportional to Rm⁻¹ asymptotically, the other a positive limiting input in the reduced equations. The latter stores energy proportional to Rm. I give the transport kernel and the small-scale current requirement if stored energy instead remains bounded.

A controlled comparison within reduced MHD with an integrable transverse flow. It provides a null test for heating scans. It cannot establish the large-Rm law for a chaotic three-dimensional braid with tearing, or justify a diverging fluctuation amplitude at fixed guide field.

Separate the role of the two-end driving statistics from that of small-scale dissipation by solving an invariant sector of the driven reduced MHD problem.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 line_tied.py with SciPy and NumPy. Direct quadrature of the averaged driver covariance followed by a geometric tail sum is checked against 1,099 individual echoes at each diffusivity. The printed storage ratios omit the fixed dimensional factors.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 line_tied.py`.

## Sources

[Official statement for PC-15535](https://openrsi.foundation/openrsi-physics/commons/p/PC-015535/)

- [Parker problem review](https://doi.org/10.1007/s41116-020-00026-5)
- [Rappazzo et al., nonlinear dynamics of the Parker scenario](https://arxiv.org/abs/0709.3687)
- [Resolution study in the question](https://arxiv.org/abs/2606.29429)
