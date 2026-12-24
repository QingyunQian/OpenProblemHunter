# PC-4591 · A linear entropy-circulation inequality and a finite-power efficiency deficit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Isoperimetric finite-time power and efficiency bounds for a three-state heat engine](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4591)

**Full solution**. Three-state engine on any of the allowed connected graphs, with no speed or variation budget on the two controls.

I give a controls-only constant $`C`$ for $`|\oint T\,dS|\le C L`$, prove that a uniform quadratic replacement fails, and combine it with a gap-span bound and positive-heat bound to constrain power and efficiency jointly.

The constants are conservative. Sharpness is for the small-length exponent when both intervals have interior, not for the numerical prefactor. Units have Boltzmann constant one.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
