# PC-16220 · Finite-edge holonomies in the Lorentzian scalar and tensor constraints

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016220/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A quadratic difference of two full-connection edge holonomies admits an explicit matter counterterm. Through linear perturbation theory the deformed algebra retains its seed structure function. Both physical transfer matrices acquire a nonpolynomial wave-number factor. The correction has finite spatial range and cannot be absorbed in the old local coefficients. If arbitrary finite-range counterterms are admitted, closure alone cannot make the signal compulsory.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [De Sousa, Barrau and Martineau, generalized holonomy corrections](https://arxiv.org/abs/2409.06441) and [extended counterterms](https://arxiv.org/abs/2506.14308) address the background and local counterterm ansätze.
* [Wu, Bojowald and Ma, Anomaly freedom in perturbative models of Euclidean loop quantum gravity](https://arxiv.org/abs/1809.04465), Section V, motivates retaining spatial derivatives and checking internal gauge covariance.
* [Cailleteau et al., scalar anomaly cancellation](https://arxiv.org/abs/1111.3535), Eqs. (9)–(10), (24)–(29), (51)–(60), and [the scalar, vector and tensor extension](https://arxiv.org/abs/1206.6736), Eqs. (16)–(31), specify the seed. The full-edge insertion and its additional counterterm are the construction here.
* The result uses the order counting of linear cosmological perturbation theory. It does not give an all-orders Hamiltonian constraint, a unique ultraviolet regulator or a state selection rule.

Text and data CC BY 4.0. Code Apache-2.0.
