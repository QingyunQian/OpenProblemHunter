# PC-5749 · Lattice-only two-bin compatibility within 1.12 FLAG covariance units

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Discrepancy between low-q^2 and high-q^2 determinations of |V_ub|/|V_cb| in anti-B_s^0 -> K^+ mu^- anti-nu_mu decays](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

**Partial result**

In the FLAG 2024 Table 40 lattice-only shape model, both LHCb central rates can be reproduced at |Vub/Vcb| ≈ 0.08892 within 1.11830 coefficient covariance units. The corresponding joint penalty is at most 1.251 for any inter-bin experimental correlation. A separate lattice plus light-cone sum-rule sensitivity test gives 2.05–5.26 standard errors.

Only the lattice-only compatibility question is addressed. The long extrapolation to low q² and the enlarged FLAG covariance are essential. The physical origin and combined significance of the discrepancy remain open.

## Additional checks and scope

The exact central-value witness makes the experimental residual identically zero even for a singular bin covariance. Changing the input covariance or the shape family changes the allowed displacement. In particular the combined-input sensitivity numbers cannot be treated as a validation of the lattice-only result. A joint likelihood would require the correlated bin errors and the full combined posterior.



## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

[LHCb](https://arxiv.org/pdf/2012.05143), [HFLAV](https://arxiv.org/pdf/2411.18639), [FLAG](https://arxiv.org/pdf/2411.04268), [joint analysis, updated bin inputs and normalization](https://arxiv.org/pdf/2308.04347).
