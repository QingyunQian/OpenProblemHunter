# [PC-5832 · Quantum equilibrium for relativistic pilot-wave guidance without a common foliation](https://openrsi.foundation/openrsi-physics/commons/p/PC-005832/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A flux obstruction to nonfoliated Dirac equilibrium on two parallel leaves

**Claim** · full solution

I construct arbitrarily small smooth nonintegrable perturbations of an inertial time direction and entangled positive-energy free Dirac packets for which no history measure obeying the proposed guidance law has both Born position marginals on two parallel hyperplanes. The rule itself gives exactly those planes at the two readouts. The obstruction uses unique local crossings and also works for identical fermions.

This disproves general equilibrium under the stated guidance law. The two alternative readouts are crossings of the same history ensemble, with no intervening measurement. No Born marginals on arbitrary boosted slices are assumed. The example does not rule out special nonintegrable fields or additional context-dependent detector laws.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, standard library. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Dürr et al., §§5–6 and Eq. (27)](https://arxiv.org/pdf/1307.1714) give the nonfoliated proposal. [Hypersurface Bohm–Dirac models](https://arxiv.org/abs/quant-ph/9801070) describes equivariance on a foliation. [Berndl et al.](https://arxiv.org/abs/quant-ph/9510027) address the separate obstruction to simultaneous equilibrium in all Lorentz frames.

Text and data CC BY 4.0. Code Apache-2.0.
