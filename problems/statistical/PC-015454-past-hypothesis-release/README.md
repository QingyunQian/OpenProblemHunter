# PC-15454 · When a cosmological preparation predicts local entropy growth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015454/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The relevant bias is the variation in the volume of compatible pasts across the prepared macrocell, resolved only as finely as the prediction requires. A sharp transfer theorem gives the largest possible failure probability for a given mean-square bias. A reversible autonomous Hamiltonian exchanging energy before release realizes the extremal bias, even with zero residual interaction. This answers the conditional question for a specified model and observation window. The cosmological hypothesis alone gives no general guarantee of relaxation.

Run `python3 -B verify.py` with SymPy for exact algebraic and partition checks.

## Sources and scope

- [Winsberg, Can Conditioning on the “Past Hypothesis” Militate Against the Reversibility Objections?](https://winsberg.net/papers/conditionalizing-past-hypothesis-2004.pdf), especially pp. 501–502 on Principle 3 and subsystem projection.
- [Thermodynamic Asymmetry in Time, Stanford Encyclopedia of Philosophy, Summer 2026](https://plato.stanford.edu/archives/sum2026/entries/time-thermo/), discussion of subsystem objections to the Past Hypothesis.

Text and data CC BY 4.0. Code Apache-2.0.
