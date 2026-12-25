# PC-2165 · Exact transverse beta-binomial weights in a polarized Haldane-Shastry ring and the first-harmonic identity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact infinite-temperature spin structure factor at the first lattice momentum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2165)

**Full solution**. All finite lengths and real times. The zero-polarization identity has prior work under another problem number. The new result concerns transverse coherences at arbitrary polarization, including multicolor exchange, via a different proof by algebraic deformation.

For a product diagonal spin state with probabilities $`p_a,p_b`$, let $`\delta=p_a-p_b`$. The normalized transverse correlation for $`|a\rangle\langle b|`$ at the first momentum has weights $`p_a(1+\delta)_j(1-\delta)_{L-1-j}/[j!(L-1-j)! L]`$ on the equally spaced frequencies. Here parentheses denote rising factorials. The tracial spin formula follows by rotation. The Euler-scale weight converges to a beta distribution and collapses to an edge under full polarization.

No claim of priority for the unpolarized equality. This gives an alternative independent trace argument for it, and a polarization-dependent law for the transverse observable. The spin state is stationary. The Hamiltonian has no Zeeman field.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
