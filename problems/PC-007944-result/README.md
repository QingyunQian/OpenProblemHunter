# PC-7944 · Identical expansion spectra with different velocity exponents and a conditional scaling law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Relating time-of-flight momentum scaling to in-trap velocity increments](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7944)

**Partial result**. Relation and non-identifiability for a fixed snapshot ensemble in quasi-two dimensions, with explicit release, flow and higher-statistics assumptions.

Assume $`E_v(k)\propto k^3 n(k)`$ over the fitted band with small out-of-band increment errors. Establishing this proportionality in a physical vortex or sound flow is open here. All counterexamples below are vortex-free compressible waves. They do not settle higher moments for vortex-dominated flows. Under spectral dominance and ballistic readout, $`n(k)\sim k^{-\alpha}`$ implies $`\zeta_2=\alpha-4`$ for $`4<\alpha<6`$. I construct ensembles with exactly the same momentum distribution, the same second-order exponent, and distinct higher-order exponents. Even second order fails without a flow restriction.

These are kinematic statements at the chosen sampling stage. The counterexamples are admissible wave snapshots, not claims about universal attractors of a particular stirring protocol. A measured power law alone cannot establish a cascade direction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
