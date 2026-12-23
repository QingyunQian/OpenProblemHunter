# PC-90693 · Neither magnetic-response gap can close at any positive power of the thermal distance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Analytic relations and sharp non-perturbative bounds for critical 3D Ising CFT data and magnetic response (3D Ising Track 1)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90693)

**Partial result**. Both critical separation questions. I use the thermal and critical estimates stated in recent Hexagon preprints as explicit mathematical inputs. The conclusion is a subpower lower bound, short of constant separation.

Write $`t=\beta_c-\beta`$. For each $`\varepsilon>0`$, both $`\chi_2\chi_6/\chi_4^2-4`$ and $`\pi^2/12-\theta^2(-\chi_4)/(6\chi_2)`$ divided by $`t^\varepsilon`$ tend to infinity. A uniform conditional block variance estimate also gives a sufficient one-scale condition for both strict critical inequalities.

The two recent Hexagon manuscripts are preprints. This argument uses their stated results without independently verifying those manuscripts. Logarithmic closure of either gap is still possible under the bound proved here.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
