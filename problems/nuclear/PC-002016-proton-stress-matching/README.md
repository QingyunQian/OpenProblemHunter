# PC-2016 · A matched proton stress coefficient in QCD with soft photons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002016/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The coefficient exists as a renormalized response to curvature in the low-energy theory. It has a finite matching prescription, a conventional additive contact term and a compulsory long-distance completion. A one-loop calculation exhibits the surviving logarithm after classical subtraction.

Run `python3 -B verify.py` using Python 3 with NumPy, SciPy and SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Classical construction](https://arxiv.org/pdf/2006.06602), [Mejia and Schweitzer](https://arxiv.org/pdf/2511.21916), Eq. (20), and [Lorcé and Schweitzer](https://arxiv.org/pdf/2501.04622), Sec. 11, motivate the long-distance problem. [Freese](https://arxiv.org/abs/2609.33151) discusses static force-field signs.
* [Hill](https://arxiv.org/pdf/1605.02613), Eqs. (8)–(9), treats the elastic soft function. [Chiral EFT with an external metric](https://arxiv.org/pdf/2006.05890) and [the nucleon curvature coefficient](https://arxiv.org/pdf/2104.13954) supply the operator context.
* [Metz, Pasquini and Rodini](https://arxiv.org/pdf/2104.04207), Eqs. (16)–(21), give the point-particle integrals. The subtraction and matching argument assumes perturbative QED and ordinary low-energy EFT locality.

Text and data CC BY 4.0. Code Apache-2.0.
