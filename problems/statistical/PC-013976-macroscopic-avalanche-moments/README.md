# PC-13976 · Sharp exit and jump moment exponents on macroscopic avalanches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Avalanche extent exponent for stationary one-dimensional activated random walk](https://openrsi.foundation/openrsi-physics/commons/p/PC-013976/)

**Partial result**

With $\alpha$ the standalone count exponent, $\Pr(R_n\ge m)\ge c_\varepsilon m^{-\alpha-\varepsilon}$ uniformly up to $\lfloor(n-1)/2\rfloor$, and $\alpha<1/2$. For any $0<a<1/2$ and $p\ge1$, the limsup logarithmic moment exponents of the exit count and the jump count, each restricted to $R_n\ge an$, are exactly $(p-1)\alpha$ and $2p+(p-1)\alpha$. If $\alpha>0$, along a common sequence there are avalanches reaching an end with $n^{\alpha+o(1)}$ losses and $n^{2+\alpha+o(1)}$ jumps with probability $n^{-\alpha+o(1)}$.

The moment exponents concern unnormalized restricted moments. The unweighted macroscopic reach probability may also contain many low-loss events. I do not identify its exponent or assume that a power law exists.

## Reproduction

Read [solution.md](submission/solution.md). From submission/ run `python3 verify.py` with SymPy and `python3 potentials.py` for the auxiliary identities. No empirical extrapolations are used.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013976/)

[R] [PC-91532, proof §§1–6, pinned version](https://github.com/QingyunQian/OpenProblemHunter/blob/f507b9f2ad133c3cec9924257327c90829f6864a/problems/statistical/PC-091532-arw-count-remixing-exponents/submission/solution.md). This companion argument is a submitted proof. The relevant estimates are stated below.

[O] [Stationary additions, walk paths, and odometer variances](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/supplementary/stationary-state/odometer.tex), main theorem and total-exits specialization. [H] [Sublinear number variance for stationary activated random walk on the line](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex), first theorem. These are preprint texts.

[Johnson, Junge and Meisel](https://arxiv.org/pdf/2609.31843) for the conjecture and stationarity under central drive. [Earlier PC-13976 proof on intervals](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md).
