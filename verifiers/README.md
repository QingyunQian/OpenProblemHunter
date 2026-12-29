# Physics Commons verifiers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

These are 40 independent, offline certificate checkers submitted for community evaluation. Each program tests one precisely scoped claim. An accepted input does not in general settle the parent problem. The corresponding issue explains scope, related work and negative controls. Follow the issue for the maintainers’ decision.

## Running a checker

In the selected folder, use Python 3.12 with the standard library. No package install or network access is required.

```sh
python3 -I verify.py --self-test
python3 -I verify.py certificate.json
```

Read the module docstring for the JSON schema, exact number representation, input limits and mathematical justification. A failed sufficient test can be inconclusive. The included examples exercise the checker, and some are intentionally outside the target range as labelled controls. Each folder includes dated development notes and recorded tests.

The program links below point to the current files. The issue links identify the submitted versions by commit.

## Quantum correlations, optical interference and causality

| Problem | Program | Submission |
|---|---|---|
| [PC-852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852) | [Exact three-outcome Bell separators for lossy singlets with rational settings](PC-000852/verify.py) | [#1389](https://github.com/OpenRSI-Foundation/physics-commons/issues/1389) |
| [PC-345](https://openrsi.foundation/openrsi-physics/#commons/p/PC-345) | [Exact local orthogonality certificates for independent copies of multipartite Bell tables](PC-000345/verify.py) | [#1402](https://github.com/OpenRSI-Foundation/physics-commons/issues/1402) |
| [PC-393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-393) | [Diagonal process normalization and exact adaptive causal inequalities in three binary labs](PC-000393/verify.py) | [#1400](https://github.com/OpenRSI-Foundation/physics-commons/issues/1400) |
| [PC-90109](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90109) | [Exact Gaussian-rational permanent and physicality tests for five- and six-photon product witnesses](PC-090109/verify.py) | [#1391](https://github.com/OpenRSI-Foundation/physics-commons/issues/1391) |
| [PC-90011](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90011) | [Unrestricted mixed-record postselection bounds by exact PPT tests on clipped-cube vertices](PC-090011/verify.py) | [#1530](https://github.com/OpenRSI-Foundation/physics-commons/issues/1530) |
| [PC-90108](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90108) | [Sharp classical trit bounds and simultaneous preparation and measurement noise on rational rebit witnesses](PC-090108/verify.py) | [#1539](https://github.com/OpenRSI-Foundation/physics-commons/issues/1539) |

## Quantum operations and information

| Problem | Program | Submission |
|---|---|---|
| [PC-861](https://openrsi.foundation/openrsi-physics/#commons/p/PC-861) | [Exact PPT Choi dual obstructions for deterministic bipartite mixed-state LOCC](PC-000861/verify.py) | [#1427](https://github.com/OpenRSI-Foundation/physics-commons/issues/1427) |
| [PC-2372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372) | [Exact adaptive Kraus trees for deterministic multipartite pure-state LOCC](PC-002372/verify.py) | [#1407](https://github.com/OpenRSI-Foundation/physics-commons/issues/1407) |
| [PC-90015](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90015) | [Exact all-parity IQP audit for finite dyadic sampler tables](PC-090015/verify.py) | [#1398](https://github.com/OpenRSI-Foundation/physics-commons/issues/1398) |
| [PC-90039](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90039) | [Exact Pauli fourth moments and spectral-cone certificates for fixed Schmidt embeddings](PC-090039/verify.py) | [#1416](https://github.com/OpenRSI-Foundation/physics-commons/issues/1416) |
| [PC-90042](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90042) | [Rational interval certificates for least-distinguishable spectra and active moments](PC-090042/verify.py) | [#1430](https://github.com/OpenRSI-Foundation/physics-commons/issues/1430) |
| [PC-90066](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90066) | [Exact assisted-capacity separation certificates with rational Hermitian factorizations](PC-090066/verify.py) | [#1428](https://github.com/OpenRSI-Foundation/physics-commons/issues/1428) |
| [PC-1400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1400) | [Local support obstructions and exact single-site Pauli barriers in planar CSS projector memories](PC-001400/verify.py) | [#1525](https://github.com/OpenRSI-Foundation/physics-commons/issues/1525) |
| [PC-1734](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1734) | [Single-round CSS syndrome extraction on a grid](PC-001734/verify.py) | [#1528](https://github.com/OpenRSI-Foundation/physics-commons/issues/1528) |
| [PC-1737](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1737) | [Exact detector distances and minimum fault multiplicities for repeated noisy CSS extraction circuits](PC-001737/verify.py) | [#1532](https://github.com/OpenRSI-Foundation/physics-commons/issues/1532) |
| [PC-2939](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2939) | [Certified finite passive CSS lifetimes with optimal recovery and locally thermal Pauli jumps](PC-002939/verify.py) | [#1540](https://github.com/OpenRSI-Foundation/physics-commons/issues/1540) |
| [PC-3071](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3071) | [Two-sided feedback heat and dissipation certificates with overlapping jump budgets](PC-003071/verify.py) | [#1533](https://github.com/OpenRSI-Foundation/physics-commons/issues/1533) |
| [PC-3403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3403) | [Uniform sampled qubit contraction and explicit violation tests for state-dependent transverse gain](PC-003403/verify.py) | [#1541](https://github.com/OpenRSI-Foundation/physics-commons/issues/1541) |
| [PC-3405](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3405) | [Exact switched homodyne record equivalence and finite-budget TV witness from physical operators](PC-003405/verify.py) | [#1529](https://github.com/OpenRSI-Foundation/physics-commons/issues/1529) |
| [PC-3407](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3407) | [Exact mixing, stationary leakage and exit-time enclosures for nonlinear diffusive qubit feedback](PC-003407/verify.py) | [#1524](https://github.com/OpenRSI-Foundation/physics-commons/issues/1524) |
| [PC-90009](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90009) | [All-length Lyapunov certificates and exact end response for mixed dispersive channels](PC-090009/verify.py) | [#1537](https://github.com/OpenRSI-Foundation/physics-commons/issues/1537) |
| [PC-90037](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90037) | [Signed Floquet winding and finite noisy-record certificates for triangulated pulsed Pauli drives](PC-090037/verify.py) | [#1535](https://github.com/OpenRSI-Foundation/physics-commons/issues/1535) |
| [PC-90055](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90055) | [Matrix-free noncommuting charging bounds for Pauli sums with auxiliary qubits](PC-090055/verify.py) | [#1523](https://github.com/OpenRSI-Foundation/physics-commons/issues/1523) |
| [PC-90063](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90063) | [Uniform energy-drift obstructions to Gibbs memory with feedback on moving Pauli supports](PC-090063/verify.py) | [#1534](https://github.com/OpenRSI-Foundation/physics-commons/issues/1534) |

## Statistical mechanics and stochastic processes

| Problem | Program | Submission |
|---|---|---|
| [PC-90001](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90001) | [Exact four-dimensional SAW endpoint moments, shell histograms and bridge-growth certificates](PC-090001/verify.py) | [#1426](https://github.com/OpenRSI-Foundation/physics-commons/issues/1426) |
| [PC-90016](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90016) | [Finite-lattice and modular-rank certificates excluding bounded ODEs for the 3D Ising pressure](PC-090016/verify.py) | [#1422](https://github.com/OpenRSI-Foundation/physics-commons/issues/1422) |
| [PC-90027](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90027) | [Rational SAW growth and strict contraction certificates of hard-core uniqueness](PC-090027/verify.py) | [#1424](https://github.com/OpenRSI-Foundation/physics-commons/issues/1424) |
| [PC-90110](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90110) | [Exact first-zero isolation and finite-box upper bounds for the Lee–Yang edge](PC-090110/verify.py) | [#1418](https://github.com/OpenRSI-Foundation/physics-commons/issues/1418) |
| [PC-90064](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90064) | [Exact reflected-word certificates for robust dissipation at finite TV error](PC-090064/verify.py) | [#1431](https://github.com/OpenRSI-Foundation/physics-commons/issues/1431) |
| [PC-843](https://openrsi.foundation/openrsi-physics/#commons/p/PC-843) | [Checking solver-supplied automata for square-lattice walks](PC-000843/verify.py) | [#1536](https://github.com/OpenRSI-Foundation/physics-commons/issues/1536) |
| [PC-849](https://openrsi.foundation/openrsi-physics/#commons/p/PC-849) | [Certified global finite-resolution Bloch nets for the random hopping spectrum](PC-000849/verify.py) | [#1544](https://github.com/OpenRSI-Foundation/physics-commons/issues/1544) |
| [PC-90018](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90018) | [Rigorous inverse-square Ising disorder tests via two positive-vector pressure bounds](PC-090018/verify.py) | [#1546](https://github.com/OpenRSI-Foundation/physics-commons/issues/1546) |
| [PC-90057](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90057) | [Certified uniform covers of the full-line critical almost Mathieu spectrum over frequency intervals](PC-090057/verify.py) | [#1527](https://github.com/OpenRSI-Foundation/physics-commons/issues/1527) |

## Numerical analysis, matrix inequalities and geometry

| Problem | Program | Submission |
|---|---|---|
| [PC-90013](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90013) | [Exact algebraic 17-stage SSPRK feasibility via polynomial reduction and root isolation](PC-090013/verify.py) | [#1413](https://github.com/OpenRSI-Foundation/physics-commons/issues/1413) |
| [PC-90026](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90026) | [Exact IMEX exclusion trees using two-color scalar path moments and unbounded diagonal boxes](PC-090026/verify.py) | [#1429](https://github.com/OpenRSI-Foundation/physics-commons/issues/1429) |
| [PC-90046](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90046) | [Rigorous two-sided refined BMV gap certificates for complex Hermitian inputs](PC-090046/verify.py) | [#1409](https://github.com/OpenRSI-Foundation/physics-commons/issues/1409) |
| [PC-90049](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90049) | [Certifying continuous families of periodic binary discs by exact Bernstein subdivision](PC-090049/verify.py) | [#1411](https://github.com/OpenRSI-Foundation/physics-commons/issues/1411) |
| [PC-90112](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90112) | [Exact free-cluster contact counts and exhaustive small FCC comparisons](PC-090112/verify.py) | [#1396](https://github.com/OpenRSI-Foundation/physics-commons/issues/1396) |
| [PC-841](https://openrsi.foundation/openrsi-physics/#commons/p/PC-841) | [Exact homothetic optimum, contacts and strict density test for periodic octahedron motifs](PC-000841/verify.py) | [#1526](https://github.com/OpenRSI-Foundation/physics-commons/issues/1526) |
| [PC-90003](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90003) | [Exact translated-pair and density certificates for periodic regular-heptagon packings](PC-090003/verify.py) | [#1542](https://github.com/OpenRSI-Foundation/physics-commons/issues/1542) |

## Attribution

References and prior submissions are listed in the programs and submission threads. See the [repository license statement](../README.md) and any file-specific notices.
