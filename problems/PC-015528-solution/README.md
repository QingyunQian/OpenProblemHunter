# [PC-15528 · Pseudospin-current back-action on the synthetic skyrmion texture under pump depletion in three-wave mixing](https://openrsi.foundation/openrsi-physics/commons/p/PC-015528/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Two power-induced reversals of the outgoing Hall angle in a depleted three-wave skyrmion

**Claim** · full solution

I solve three diffracting envelopes with a spatially phased grating. In a specified single-skyrmion crystal the transverse output slope in units of incident tilt goes from −0.02667 in the small-probe limit to +0.00575 and −0.00209 at idler/pump peak photon flux ratios 5 and 9. Reversing grating winding reverses the Hall signal. At ratio 5 the pump acquires transient equatorial winding and the exit displacement still has the original sign.

A numerical prediction for the stated crystal, pump and launch. The grating is modeled at envelope level. Mesh, window, reflection and flux checks test convergence empirically. The sign reversals concern the winding-odd centroid slope, without assuming adiabaticity or quantized response.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12.3 with NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

[Karnieli et al., Nature Communications 12, 1092 (2021)](https://www.nature.com/articles/s41467-021-21250-z) supplies the undepleted two-component Hamiltonian and poses the feedback question. [Fully nonlinear three-wave geometric phase](https://arxiv.org/abs/2003.03075) treats the complementary plane-wave effect.

Text and data CC BY 4.0. Code Apache-2.0.
