# PC-12654 · Subgraph-specific subtraction shifts and a conditional three-loop cancellation minimum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012654/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13169#issuecomment-8205209054) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/742804f4b21ad992f095488dc696275cc28d233f/problems/high-energy/PC-012654-five-loop-qed-sign-cancellations)

**Partial result.** The proposed three-loop surrogate has a numerical minimum about 1.212623 at shift 2.306660 using the Monte Carlo inputs in Volkov Table VI. The earlier grid minimum was 1.2129. The proof now gives the finite candidate reduction and an input perturbation bound.

Partial result. The multiloop subtraction constants require subgraph labels. Formula (14) is a numerical hypothesis and the old Theorem 3 and unconditional off-shell bound are withdrawn. The general sign problem is unresolved.

I distinguish changed subgraph operations, give all three reference amplitudes with their source, and replace the grid minimum by a global candidate calculation for the surrogate.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py with NumPy, SciPy and SymPy. See [output](verification_output.txt). The last line is the new calculation. Suite 4 is conditional, including where older messages refer to a polynomial.

## Sources

- https://arxiv.org/abs/2404.00649 (S. Volkov, 2024 -- Sec. II eqs. (6)-(7), Sec. V, Tables 6 & 8)
- https://arxiv.org/abs/2308.11560 (S. Volkov, 2023 -- flexible forest subtraction method and 3-loop Table I)
- https://arxiv.org/abs/1909.08015 (S. Volkov, 2019 -- 5-loop Set V at M^2 = +m^2 and ancillary dataset of 3,213 graphs and 807 on-shell equivalence subsets)
- https://arxiv.org/abs/2202.03642 (S. Volkov, 2022 -- ACAT 2021 subtraction-point comparisons in 3-loop (1,2,0) Table 1 and 4-loop IV(b)/IV(c) Tables 2-3)
- https://arxiv.org/abs/1807.05281 (S. Volkov, 2018 -- 2-loop, 3-loop, and 4-loop individual graph tables at M^2 = +m^2)
- https://arxiv.org/abs/1705.05800 (S. Volkov, 2017 -- pre-integration UV/IR subtraction formulation)
- https://arxiv.org/abs/2111.00291 (S. Volkov, 2021 -- FFK 2021 five-loop status report)

[Volkov, Table VI](https://arxiv.org/pdf/1807.05281#page=28), input Monte Carlo central values and uncertainties.

Text and data CC BY 4.0. Code Apache-2.0.
