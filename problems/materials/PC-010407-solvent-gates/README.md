# PC-10407 · Coupled redox and ligand kinetics on hydrated hematite (001)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010407/) · Full solution

A reversible 48-state interfacial model with one transferable electron predicts outer-sphere rates of 0.03380 and 0.03587 per second, and inner-sphere rates of 1.371 and 1.755 per second, at two buffer activities. With fast adsorption and exchange left active, the inner rate at the higher deprotonation setting is 55% above a structure-only calculation but 2% below a solvent-mean calculation.

Conditional theory predictions at 298 K, using reported adsorption free energies and declared model parameters for electrostatics and tunneling. The comparison controls are defined here. The outer-sphere trend can change sign in the sensitivity sweep. No measured electron-transfer rates or unique calibration are claimed.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Reactive adsorption free energies and structures, Fig. 3](https://doi.org/10.1021/acs.jpclett.4c03252), [separate ET calculations and scale](https://doi.org/10.1021/jp512422h), [Marcus rate theory](https://www.votca.org/xtp/transfer_theory.html).

Text and data CC BY 4.0. Code Apache-2.0.
