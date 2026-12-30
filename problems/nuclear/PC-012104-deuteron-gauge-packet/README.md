# PC-12104 · A deterministic preparation bound for an incoming deuteron in Hamiltonian QCD

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012104/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A symmetry-sector encoding, variational spectral certificate and binary preparation circuit give a constructive if very expensive resource bound. The success probability is one. Each momentum branch is phased against a fixed microscopic reference with a certified nonzero overlap. The count depends on both the finite gap and the actual overlap. The table reports cost sensitivity only. The earlier fixed-overlap design count is withdrawn. The certificate can be checked adaptively without inserting an empirical binding energy for the finite-lattice gap.

Run `python3 -B verify.py` using Python 3 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Gauge-theory lecture notes](https://arxiv.org/abs/2507.15840) and [quantum gauge simulation survey](https://arxiv.org/abs/2605.20417) provide the setting. [Nuclear mass resource study](https://arxiv.org/abs/2603.00946) and [axial-gauge simulation](https://arxiv.org/abs/2608.16783) are distinct resource estimates.
* [Deuteron quantum numbers](https://lxmi.mi.infn.it/~colo/Didattica/Nucleare/2012_13/deuteron.pdf) motivate the channel. [Circuit synthesis](https://arxiv.org/abs/quant-ph/0406176) and [uniformly controlled rotations](https://arxiv.org/abs/quant-ph/0407010) give standard state-synthesis background.
* The cost is a worst-case upper bound with classical preprocessing. The sample spectral condition is illustrative.

Text and data CC BY 4.0. Code Apache-2.0.
