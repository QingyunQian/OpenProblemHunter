# PC-16132 · An exact pathway correction to elastic shoving

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-016132/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Common rescaling of local barriers leaves the sign of the net correction undetermined. In a reversible rearrangement network a competition between barrier heterogeneity and rerouting fixes it exactly. Changing the flow among available paths always lowers the relaxation time compared with keeping the old flow. Serial bottlenecks can overwhelm this reduction relative to a single-volume shoving law.

Run `python3 -B verify.py` with NumPy. The supplied test uses independently generated synthetic local transition records, fast strain measurements and held-out structural correlations. No experimental accuracy claim is made.

## Sources and scope

- [Dyre, Solid-that-flows picture of glass-forming liquids](https://arxiv.org/pdf/2311.14460), especially the discussion of the shoving model and temperature-dependent path selection.
- [Pica Ciamarra, Dyre, Lerner and Wyart, Theories of the Glass Transition Based on Local Excitations](https://arxiv.org/abs/2603.05209), for the broader comparison of local-excitation explanations.
- [The Role of Excitations in Supercooled Liquids](https://arxiv.org/abs/2405.00788), for the distinction between changing excitations and the common-rescaling hypothesis tested here.

Text and data CC BY 4.0. Code Apache-2.0.
