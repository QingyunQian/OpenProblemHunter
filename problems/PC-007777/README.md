# PC-7777 · An aging electronic force, a rate maximum at fixed leakage and collective dilution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7777) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A renewing frustrated-domain model produces an analytically specified colored force. At fixed temperature and cavity leakage its memory scan gives a 5.69-fold bright reaction rate at the example setting but only a 1.022-fold ratio at one-percent participation. A nonstationary waiting-time scan also turns over.

Whole possibility and response question within a specified aging force model. The reacting surface and weak-transmission law give a calculable rate, including leakage and thermal baselines.

This gives sufficient conditions. It does not establish a material-specific electronic glass, infer its force experimentally or predict large changes for a tagged molecule at vanishing participation.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3, NumPy and SciPy.

## References

[Glassy electronic force proposal](https://doi.org/10.1021/acs.chemrev.4c00711), [bath turnover](https://arxiv.org/abs/2411.07616), [two-mode comparison](https://arxiv.org/abs/2507.13897).
