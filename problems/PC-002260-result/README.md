# PC-2260 · Uniform all-later-window equilibration bounds for a local scalar spin current

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Equilibration timescale of local observables under the non-Abelian Eigenstate Thermalization Hypothesis](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260)

**Full solution**. Determine the size and total-spin scaling for a specified SU(2) quench, local tensor and fixed tolerance under the stated RMS definition.

For every allowed subextensive spin sequence the time is bounded above and below by positive size-independent constants. A strong local exchange fixes a precession frequency. Weak but fixed couplings allow an all-times quadrature bound, without inferring dynamics from an ETH variance.

The chosen tolerance is 0.75 in units of nearly unit initial deviation. The result is for that test, not a mixing time at arbitrarily small tolerance. Nonintegrability and ETH for the generic frustrated host are the physical regime assumptions of the question. The estimates do not require or establish ETH.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
