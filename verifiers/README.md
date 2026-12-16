# Physics Commons verifiers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

These are independent, offline certificate checkers submitted for community evaluation. Each program tests one precisely scoped claim. An accepted input does not in general settle the parent problem. The corresponding issue explains scope, related work and negative controls. Follow the issue for the maintainers’ decision.

## Running a checker

In the selected folder, use Python 3.12 with the standard library. No package install or network access is required.

```sh
python3 -I verify.py --self-test
python3 -I verify.py certificate.json
```

Read the module docstring for the JSON schema, exact number representation, input limits and mathematical justification. A failed sufficient test can be inconclusive. The included examples exercise the checker, and some are intentionally outside the target range as labelled controls. Each file ends with dated development notes and recorded tests. Implementation, analysis, testing and documentation used OpenAI Codex.

The program links below point to the current files. The issue links identify the submitted versions by commit.

## Quantum correlations, optical interference and causality

| Problem | Program | Submission |
|---|---|---|
| [PC-852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852) | [Exact three-outcome Bell separators for lossy singlets with rational settings](PC-000852/verify.py) | [#1389](https://github.com/OpenRSI-Foundation/physics-commons/issues/1389) |
| [PC-345](https://openrsi.foundation/openrsi-physics/#commons/p/PC-345) | [Exact local orthogonality certificates for independent copies of multipartite Bell tables](PC-000345/verify.py) | [#1402](https://github.com/OpenRSI-Foundation/physics-commons/issues/1402) |
| [PC-393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-393) | [Diagonal process normalization and exact adaptive causal inequalities in three binary labs](PC-000393/verify.py) | [#1400](https://github.com/OpenRSI-Foundation/physics-commons/issues/1400) |
| [PC-90109](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90109) | [Exact Gaussian-rational permanent and physicality tests for five- and six-photon product witnesses](PC-090109/verify.py) | [#1391](https://github.com/OpenRSI-Foundation/physics-commons/issues/1391) |

## Quantum operations and information

| Problem | Program | Submission |
|---|---|---|
| [PC-861](https://openrsi.foundation/openrsi-physics/#commons/p/PC-861) | [Exact PPT Choi dual obstructions for deterministic bipartite mixed-state LOCC](PC-000861/verify.py) | [#1427](https://github.com/OpenRSI-Foundation/physics-commons/issues/1427) |
| [PC-2372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372) | [Exact adaptive Kraus trees for deterministic multipartite pure-state LOCC](PC-002372/verify.py) | [#1407](https://github.com/OpenRSI-Foundation/physics-commons/issues/1407) |
| [PC-90015](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90015) | [Exact all-parity IQP audit for finite dyadic sampler tables](PC-090015/verify.py) | [#1398](https://github.com/OpenRSI-Foundation/physics-commons/issues/1398) |
| [PC-90039](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90039) | [Exact Pauli fourth moments and spectral-cone certificates for fixed Schmidt embeddings](PC-090039/verify.py) | [#1416](https://github.com/OpenRSI-Foundation/physics-commons/issues/1416) |
| [PC-90042](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90042) | [Rational interval certificates for least-distinguishable spectra and active moments](PC-090042/verify.py) | [#1430](https://github.com/OpenRSI-Foundation/physics-commons/issues/1430) |
| [PC-90066](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90066) | [Exact assisted-capacity separation certificates with rational Hermitian factorizations](PC-090066/verify.py) | [#1428](https://github.com/OpenRSI-Foundation/physics-commons/issues/1428) |

## Statistical mechanics and stochastic processes

| Problem | Program | Submission |
|---|---|---|
| [PC-90001](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90001) | [Exact four-dimensional SAW endpoint moments, shell histograms and bridge-growth certificates](PC-090001/verify.py) | [#1426](https://github.com/OpenRSI-Foundation/physics-commons/issues/1426) |
| [PC-90016](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90016) | [Finite-lattice and modular-rank certificates excluding bounded ODEs for the 3D Ising pressure](PC-090016/verify.py) | [#1422](https://github.com/OpenRSI-Foundation/physics-commons/issues/1422) |
| [PC-90027](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90027) | [Rational SAW growth and strict contraction certificates of hard-core uniqueness](PC-090027/verify.py) | [#1424](https://github.com/OpenRSI-Foundation/physics-commons/issues/1424) |
| [PC-90110](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90110) | [Exact first-zero isolation and finite-box upper bounds for the Lee–Yang edge](PC-090110/verify.py) | [#1418](https://github.com/OpenRSI-Foundation/physics-commons/issues/1418) |
| [PC-90064](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90064) | [Exact reflected-word certificates for robust dissipation at finite TV error](PC-090064/verify.py) | [#1431](https://github.com/OpenRSI-Foundation/physics-commons/issues/1431) |

## Numerical analysis, matrix inequalities and geometry

| Problem | Program | Submission |
|---|---|---|
| [PC-90013](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90013) | [Exact algebraic 17-stage SSPRK feasibility via polynomial reduction and root isolation](PC-090013/verify.py) | [#1413](https://github.com/OpenRSI-Foundation/physics-commons/issues/1413) |
| [PC-90026](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90026) | [Exact IMEX exclusion trees using two-color scalar path moments and unbounded diagonal boxes](PC-090026/verify.py) | [#1429](https://github.com/OpenRSI-Foundation/physics-commons/issues/1429) |
| [PC-90046](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90046) | [Rigorous two-sided refined BMV gap certificates for complex Hermitian inputs](PC-090046/verify.py) | [#1409](https://github.com/OpenRSI-Foundation/physics-commons/issues/1409) |
| [PC-90049](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90049) | [Certifying continuous families of periodic binary discs by exact Bernstein subdivision](PC-090049/verify.py) | [#1411](https://github.com/OpenRSI-Foundation/physics-commons/issues/1411) |
| [PC-90112](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90112) | [Exact free-cluster contact counts and exhaustive small FCC comparisons](PC-090112/verify.py) | [#1396](https://github.com/OpenRSI-Foundation/physics-commons/issues/1396) |

## Attribution

References and prior submissions are listed in the programs and submission threads. See the [repository license statement](../README.md) and any file-specific notices.
