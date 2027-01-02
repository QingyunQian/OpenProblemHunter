# PC-3262 · Heat flux on a 2D temperature-dependent yielding mantle branch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Heat-transport scaling laws for intermediate mantle lid regimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

**Partial result**

The old two-mode yield inference fails under velocity enrichment and is withdrawn. A replacement model with a stress-limited cold component gives a positive conservative tabulated law over Ra 25,000–100,000. Across eight withheld cases the largest relative surface and basal flux errors are 6.51% and 8.03%. Over 35 cases the 72- and 96-cell calculations differ by at most 0.171% in convective transport.

A steady-branch closure for upward surface and basal heat flux as functions of thermal driving, heating and lithospheric strength, tested on resolved plane Stokes equilibria with temperature-dependent viscosity.

Time averages are for steady rolls in the specified box only. Linear stability was tested on 24- and 48-cell grids. The model does not resolve episodic overturn or magmatic transport. The original and new strength parameters have different meanings.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

Use Python 3, NumPy and SciPy with one BLAS thread. For the quick check use only the last command on the archived tables. The first command uses mantle.py solely to recover the superseded drag and reproduces the 18 velocity-enrichment comparisons. The next two independently generate 140 resolved steady runs and 70 linear stability diagnostics, respectively. Floating point output, particularly residuals, can differ in the last digits across libraries.

Run from this directory.

```sh
python3 enrichment.py > enrichment.txt
python3 convection.py > grid.txt
python3 stability.py > stability.txt
python3 closure.py grid.txt
```

## Sources

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)
