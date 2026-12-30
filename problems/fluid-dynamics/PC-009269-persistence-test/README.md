# PC-9269 · First-turn residence times overpredict tracer superdiffusion in a four-case TTSH scan

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does tracer velocity multiscaling explain superdiffusion in active turbulence?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009269/)

**Partial result**

In a periodic TTSH simulation the velocity autocorrelation predicts the measured displacement slope to within 0.005 in six runs, but replacing it by energy-weighted first-turn survival overpredicts that slope by 0.18–0.31. Two cases have nearly matching fourth- and sixth-order short-lag relative slopes while their displacement slopes differ by 0.12.

Finite-domain numerical test of one residence model. It does not rule out a more general shared origin or establish universal exponents.

## Reproduction

In submission/ with Python 3.12, NumPy and SciPy, run the following shell commands. The end markers tell the analysis that each group is ready. See [solution](submission/solution.md) for the measured quantities.

```sh
set -e
python fluid.py 0 2 && touch real0.end
python fluid.py 1 3 && touch real1.end
python fluid.py 4 && touch real4.end
python fluid.py 5 && touch real5.end
python verify.py
```

These are chaotic time series. Compare statistical trends across machines, not individual trajectories.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009269/)

[Simulation scales and Lagrangian intermittency](https://arxiv.org/pdf/2408.06950), [advection convention in the earlier challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/12328).
