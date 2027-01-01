# Research log for PC-7938

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I replaced the leading curvature approximation by a cap integral, then derived a test that also works without taking noisy numerical derivatives.

## Verification

Checked projected area, sign of the missing tail term, both finite-difference errors and pN conversion. The 10 nm length is an illustrative hypothesis.

## Scope

These conclusions assume a local normal pressure law on the projected cap. A slope discrepancy falsifies that model only after accounting for backgrounds, transfer, roughness, and selection. The materials dependence needs a crossed equilibrium series.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007938/)

- [Silica AFM measurements](https://doi.org/10.1016/j.jcis.2022.05.004)
- [Underscreening review](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/a2cb9774-faab-4d2d-8d26-398ad77809d1/content)
