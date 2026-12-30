# PC-5749 · A common CKM ratio fits both bins within 1.12 FLAG covariance units

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Discrepancy between low-q^2 and high-q^2 determinations of |V_ub|/|V_cb| in anti-B_s^0 -> K^+ mu^- anti-nu_mu decays](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

**Full solution**

Using FLAG 2024 table 40 over the full range, I find a minimum seven-coefficient Mahalanobis displacement of 1.11830 (rounded up) that fits both LHCb central rates exactly at |Vub/Vcb| ≈ 0.08892. Hence the common-ratio fit penalty is at most 1.251 for any inter-bin experimental correlation. This conclusion is conditional on the lattice shape model, with sizeable low-q² extrapolation uncertainty.

The primary test uses the enlarged FLAG covariance and tree-level SM rates. I also give a sensitivity test for a combined sum-rule and lattice input. The fits do not establish which extrapolation is correct or reconstruct an unpublished experimental likelihood.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005749/)

[LHCb](https://arxiv.org/pdf/2012.05143), [HFLAV](https://arxiv.org/pdf/2411.18639), [FLAG](https://arxiv.org/pdf/2411.04268), [joint analysis, updated bin inputs and normalization](https://arxiv.org/pdf/2308.04347).
