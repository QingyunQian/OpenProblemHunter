# PC-14726 · An exact pressure-memory closure for cross-scale reconnection

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014726/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A discrete Volterra law for each species’ pressure and subfilter force uses only coarse fluid histories online. For every finite explicit Vlasov–Hermite–Maxwell calculation in the stated class it reproduces all retained fields and the reconnection diagnostic at each system size. The tradeoff is a potentially enormous offline table and dependence on the specified initial preparation.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [UK White Paper on Magnetic Reconnection](https://arxiv.org/abs/2512.11631) provides the cross-scale motivation. [Dong et al.](https://arxiv.org/abs/1904.02695), [Bradshaw et al.](https://arxiv.org/abs/2602.16960) and [McGrae-Menge et al.](https://arxiv.org/abs/2607.07106) give physical moment or stream models.
* [Li and Stinis](https://arxiv.org/abs/1803.02826) discuss exact memory reduction and cost. The discrete monomial recursion here works directly on the two-species kinetic stages and includes the subfilter force and the fine diagnostic.

Text and data CC BY 4.0. Code Apache-2.0.
