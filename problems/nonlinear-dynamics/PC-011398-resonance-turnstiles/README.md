# PC-11398 · Turnstiles through a resonance junction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011398/) · **Full solution**

Intersect finite-window resonance bands in phase space. Subdivide the resulting three-dimensional cuts at all seams and allocate a separate region to each multiple membership. Use the common refinement by one-step preimages to count every transfer exactly once. With bounded increments one can simultaneously choose regular cuts with volume changing at least \(k\) band memberships bounded by \(O(T^{-k})\) on a fixed finite observation volume, for fixed width ranges and window length \(T\). This concerns label changes, with no bound asserted for exchanges between disconnected components having identical labels.

Run [verify.py](verify.py) with Python 3 and mpmath, using `python3 verify.py`. The coupled-map check uses momentum overlap quadrature for window length one and interval witnesses for all sixteen ordered label pairs at window length twelve. It does not require that an invariant manifold be known or that maximum-time transport statistics be Markovian.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
