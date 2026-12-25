# PC-12413 · Thermal suppression at logarithmic penalty and a final-time obstruction for full single-site Davies noise

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sublinear energy penalties for exponentially long adiabatic runs](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12413)

**Partial result**. A positive construction for the existence reading of the KMS question and a converse for universal bath protection in the usual fixed, termwise bounded-weight encoding. The converse needs no lower bound on the global mixing gap.

I exhibit a thermal bath exciting every syndrome bit for which logarithmic penalty suffices for the entire exponential schedule. For a full single-site heat-bath generator I prove a long-hold obstruction when a bounded-weight operator connects the two low states and the local energy budget is sublinear. On a rotating, exponentially small logical field followed by a hold, the final ground population is at most one half plus a vanishing error under the stated converse conditions.

The positive example does not protect against arbitrary KMS baths. The converse assumes a static terminal hold, a low-weight logical connection and a sublinear local energy budget including the computational terms. I do not infer this last condition from bounds on individual coefficients when arbitrarily many extra terms are allowed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
