# PC-7777 · Conditional rate turnover under fixed-rms colored forcing with unmatched friction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7777) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** At fixed rms force and leakage, with no matching electronic friction, the example gives rate ratios 5.69 for the bright coordinate and 1.022 at one-percent participation. The force amplitude, memory and aging law are prescribed. The time scan changes the same memory through the chosen clock.

Conditional response of the renewing-domain model. The rate ratio tends to one under collective dilution. A cavity-mediated glass capable of producing this forcing has yet to be derived.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Glassy electronic force proposal](https://doi.org/10.1021/acs.chemrev.4c00711), [bath turnover](https://arxiv.org/abs/2411.07616), [two-mode comparison](https://arxiv.org/abs/2507.13897).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10544#issuecomment-8123846445) · [Revised argument](proof.md)
