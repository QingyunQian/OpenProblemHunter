# [PC-5742 · Derivative sign bounds for forward phonon scattering amplitudes at arbitrary chemical potential in relativistic superfluids](https://openrsi.foundation/openrsi-physics/commons/p/PC-005742/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Counterexamples to every arbitrary-density phonon sign and both small-density odd signs

**Claim** · full solution

A neutral-singlet contact flips the alternating sign at any chosen derivative order at finite chemical potential. At small chemical potential, two renormalizable families instead give arbitrarily negative or positive leading μ² coefficients in every fixed odd derivative from order three on, with fixed leading sound speed and stiffness. Within each family the homogeneous tree pressure near zero is unchanged.

I use the leading tree quasiparticle amplitude with unit external residues. Each theory has one gapless mode and fixed positive extra gaps when the coefficients are taken. The divergent bounds use families where a nonphonon gap can become small. No uniformity claim at fixed minimum gap or with finite decay widths is made.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Hui et al., Secs. 4–6](https://arxiv.org/pdf/2312.08440) give the original sign observations and small-density question.
- [LSZ analyticity analysis](https://arxiv.org/abs/2312.08441) and [current and stress tensor bounds](https://arxiv.org/abs/2412.19745) address related analyticity or positivity questions.

Text and data CC BY 4.0. Code Apache-2.0.
