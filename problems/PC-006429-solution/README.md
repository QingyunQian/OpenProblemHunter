# [PC-6429 · Sufficiency of zeroth-stage surface Hadamard data for finite-regularity semiclassical gravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-006429/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Positive finite-stress surface data with a unique fourth jet can fail adiabatic order two

**Claim** · full solution

A massive scalar with ξ=1 admits positive CCR data satisfying the ten surface equations, with a C² remainder and a unique compatible fourth metric derivative, yet with no adiabatic-order-2 development. Lacunary covariances fail the necessary H^(12/5) field-field trace test off the diagonal.

This disproves sufficiency under the stated truncated hypotheses. The example fixes a negative cosmological constant and ordinary flat-vacuum normalization. The proof does not preclude stronger data classes that impose off-diagonal microlocal control.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Juárez-Aubry et al., Sec. 4 and note 4](https://arxiv.org/pdf/2406.01498), finite surface subtraction and the proposed order-2 development.
- [Junker and Schrohe](https://arxiv.org/abs/math-ph/0109010), Sobolev wavefront formulation of adiabatic states. The threshold used here is the one specified in the problem.

Text and data CC BY 4.0. Code Apache-2.0.
