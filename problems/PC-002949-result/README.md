# PC-2949 · A remote one-bond response sum rule for the metastate exponent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Non-replica derivation of the metastate correlation decay exponent zeta in short-range Ising spin glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2949)

**Partial result**. A replica-free test of the proposed exponent in terms of a single-bond connected response between two distant spins. It applies to a periodic Gaussian metastate at any fixed positive temperature with the usual translation and finite-coupling covariance.

If $`C_{\rm MAS}(x)\asymp |x|^{-(d-\zeta)}`$, the cut-smoothed squared response summed over the specified pairs with both endpoints at distances of order $`R`$ from a fixed bond, summing coordinate orientations, scales as $`R^{\zeta+1}`$. Thus $`\zeta=4`$ requires a fifth-power law independent of dimension, and an rms unsmoothed response of at least order $`R^{5/2-d}`$ on these distant pairs. I give the exact finite-scale identity and quantify truncation of the smoothing integral.

This is an exponent identity and a necessary condition on an independently defined response. The size of that response in the spin-glass phase, and thus the numerical value of the exponent, remain undetermined.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
