# PC-2767 · Kinetic decay of freely evolving helical fields in an ionized void

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002767/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In a specified one-shell helical family, collisionless Vlasov dynamics produces a magnetic minimum in about three electron transit times and partial recovery. At 10–13 initial Alfvén times the late rms field still greatly exceeds the value obtained from the fluid stopping line. A matched exact equilibrium shows why a universal clock cannot be inferred from the field data alone.

Run `python3 -B verify.py` using Python 3 and a C++17 compiler named g++ on Linux. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Durrer and Neronov, termination-line question following Eq. 110](https://arxiv.org/pdf/1303.7121), [Cai, Zhou and Mizuno, nonhelical 2D kinetic decay](https://arxiv.org/abs/2607.13406), [NRL Plasma Formulary, p. 28](https://www.math.ualberta.ca/~bowman/m655/NRL_Formulary.pdf), [canonical-momentum construction of Vlasov equilibria](https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/from-onedimensional-fields-to-vlasov-equilibria-theory-and-application-of-hermite-polynomials/2CDFCEE5FBB9E0591821701402F32EC3).

Text and data CC BY 4.0. Code Apache-2.0.
