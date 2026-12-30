# PC-11398 · Turnstiles through a resonance junction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011398/)

**Partial result.** A joint finite-window partition counts ordered transfers at a resonance junction and supplies all sixteen coupled-map label pairs by interval checks. The small exchange estimate is kinematic. In the reviewer's uncoupled example the same orbit changes sides 20,000 times in 200,000 steps for each of T = 12, 110 and 510. Persistent dynamical barriers remain open.

Run [verify.py](verify.py) with Python 3 and mpmath, using `python3 verify.py`. See [the rerun](check.txt). The coupled-map check uses momentum overlap quadrature for window length one and interval witnesses for all sixteen ordered label pairs at window length twelve. It does not require that an invariant manifold be known or that maximum-time transport statistics be Markovian.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
