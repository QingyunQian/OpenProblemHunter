# [PC-15107 · Mechanism of repeated recollapse in the effective μ̄′ Bianchi I bounce](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15107)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Recollapse in directional-area Bianchi I: infinitely many reversals or a single maximum

**Full solution.** For the stated effective Hamiltonian I prove that the radiation example has infinitely many recollapses, while the dust data at the displayed precision have exactly one post-bounce volume maximum. Changing the initial dust density to 8.5 × 10⁻⁷ restores infinitely many. I certify entry using interval arithmetic. On the winding branch the relative loss of volume is asymptotic to 4/[3(1−w)(2πn)⁴] at turn n. I derive its first correction, identify the directional source of the sign change and exclude recollapse for a massless scalar.

The third triad rate is decisive in the late crossings. Its sine contribution alone has the opposite sign. The long-time proof and finite interval certificate are in winding.md and certify.py. A separate angle integration checks the asymptotics through 1,024 turns. The conclusion concerns volume extrema for the given initial conditions and effective prescription.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy, SciPy and python-flint (tested with 0.9.0). See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- [On the classicality and uniqueness in loop quantization of Bianchi-I spacetimes](https://arxiv.org/abs/2311.08465), Hamiltonian (3.3) and Figs. 12–15.

Text and data CC BY 4.0. Code Apache-2.0.
