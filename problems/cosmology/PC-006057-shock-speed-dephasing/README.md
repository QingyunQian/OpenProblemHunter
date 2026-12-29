# PC-6057 · A two-sided shock-speed model for the compressional decorrelation envelope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006057/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The speed of a weak relativistic shock samples an average of the two sides, suppressing dephasing by a specific factor. The two published velocity dispersions alone predict a width 0.06859. Keeping the nonlinear jump law and calibrating only the carrier gives 0.06682. The tests use the four reported fit summaries and include a second flow as a control.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Strong-transition simulations, Eq. 43 and Tables 3, 4, 6 and 7](https://arxiv.org/html/2505.17824v1), [Li, Zhang and He on swept waves](https://arxiv.org/abs/1303.2768), [equal-time spectral modeling](https://arxiv.org/abs/2604.02240).

Text and data CC BY 4.0. Code Apache-2.0.
