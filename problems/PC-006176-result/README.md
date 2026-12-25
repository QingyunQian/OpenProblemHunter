# PC-6176 · Shift lower bounds at the conjectured powers below two and above five halves by a relative propagator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Tight Frobenius light-cone lower bound on implementing the 1D shift unitary with power-law interactions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6176)

**Partial result**. Conjecture 1.2 holds as stated for $`1<\alpha<2`$ and $`\alpha>5/2`$. I get near-linear estimates in the intervening closed interval.

The required time is at least of order $`L^{\alpha-1}`$ below two, $`L/(\log L)^{3/2}`$ at two, $`L/(\log L)^{5/2-\alpha}`$ for $`2<\alpha<5/2`$, $`L/\log\log L`$ at five halves, and $`L`$ above five halves. These hold for arbitrary time dependence. The argument controls the spatial radius of the cut correction itself.

The logarithmic losses on $`2\le\alpha\le5/2`$ are upper bounds on the loss in this proof, not evidence against the conjecture. Constants can depend on the power and interaction norm scale.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
