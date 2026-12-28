# PC-7966 · Pathwise trace-norm conservation for a designed two-amplitude rotation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7966) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** The chosen skew-adjoint generator conserves the Hilbert–Schmidt amplitude norm at every contact. The identification of A = aI and B = bI with a two-branch physical state is imposed. Fresh independent signs, paired with inert opposite charges, drive the sample dynamics.

This is a sufficient example on a specified invariant sector. The backward sample affects reduction in the weak-contact limit, while the exact norm identity follows from the rotation alone.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 and NumPy.

## References

[Related PC-10940 contact model](https://github.com/OpenRSI-Foundation/physics-commons/issues/10481), [Adler](https://arxiv.org/abs/hep-th/0206120), [effective record dynamics](https://arxiv.org/abs/2610.10569). [Prior normalization proposal](https://arxiv.org/abs/2305.06706).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10495#issuecomment-8122435375) · [Revised argument](proof.md)
