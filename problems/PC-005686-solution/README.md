# [PC-5686 · Memory-function extension of quasi-equilibrium Franz–Parisi liquid dynamics](https://openrsi.foundation/openrsi-physics/commons/p/PC-005686/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Exact friction and a plateau criterion for the conditional Franz–Parisi projection

**Claim** · full solution

The moving conditional projector gives a two-time kernel with distinct tangent and dissipative vertices and an initial transient. Fading memory with vanishing transient preserves the static stationarity condition, and regular positive friction preserves the soft-mode threshold while changing its relaxation time. A surviving zero-frequency weight gives a different plateau equation, so the projection does not imply equality of arrest points without dynamical assumptions.

The identity applies on regular moment charts with finitely many modes and extends formally to all modes. The arrest tests specify the assumptions on any bulk limit or approximate branch. No finite-size ideal transition, universal numerical transition temperature or mode-coupling factorization is assumed.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with NumPy 2.2.6 and SciPy 1.15.3. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Szamel, Eqs. (8)–(17) and discussion](https://arxiv.org/pdf/2203.09543) for the conditional ensemble, local closure and open question.
- [te Vrugt and Wittkowski](https://arxiv.org/pdf/1903.00583) and [the time-dependent projection formalism in Sec. 3](https://arxiv.org/pdf/2307.00607) for projection-operator background.

Text and data CC BY 4.0. Code Apache-2.0.
