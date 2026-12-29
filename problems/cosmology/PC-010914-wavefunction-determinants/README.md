# PC-10914 · Finite determinant formulas for de Sitter MHV gluons and gravitons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010914/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A single sparse cofactor gives the standard Dirichlet Yang–Mills or Einstein wavefunction coefficient, with the two negative helicities supplied by the external polarizations. All entries are local coefficient extractions and explicit algebraic radial inverses. The determinant is large. Its specified entries and their construction cost grow strictly more slowly than the corresponding cubic diagram counts. No polynomial-size or spinor-only representation is claimed.

The proof gives the source conventions, constraints, convergence of the finite mode representation, size bounds, low-point identities, cuts and flat limit. Run `python3 -B verify.py` with SymPy for selected operator, combinatorial and size checks.

Run `python3 -B helicity.py` with NumPy for a further [physical gluon check](helicity.txt). The script evaluates the cofactor and the stationary action separately through five points with every placement of two negative helicities at one nonsingular momentum configuration per multiplicity.

## Sources and scope

- [The Cosmological Bootstrap](https://arxiv.org/abs/2203.08121) for the setting and [Gauge theory and the MHV formalism in AdS](https://arxiv.org/abs/2612.07858) for the related chiral construction. The cofactor uses the ordinary gauge action and regular Dirichlet modes.
- [Raju](https://arxiv.org/abs/1201.6449), §5 for the tree flat limit, and [four-point results](https://arxiv.org/abs/1201.6452).
- [Bonifacio et al.](https://arxiv.org/abs/2212.07370) for the ADM tensor four-point function, including the constraints and the convention for the metric perturbation.

Text and data CC BY 4.0. Code Apache-2.0.
