# PC-91695 · An exact single-batch test for all adaptive distillation protocols and a spread-uniform cap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is Reed–Muller distillation optimal among all stabilizer protocols for fifteen T states of unequal quality?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091695/)

**Partial result**

At cap 1/100 a protocol beating Reed–Muller exists if and only if one permutation-averaged, clean-error-free stabilizer branch beats it on the single batch (δ/r,δ,…,δ). Each branch gives a quadratic sign test in the low rate. At every cap at most 2^−64 Reed–Muller wins for all finite r with the same cap bound.

The finite quadratic family at 1/100 is not enumerated. The small-cap theorem uses the cubic branch classification specified in the problem.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

[Supplementary code](test.py)

Run from this directory with `python3 test.py`.

## Prior work on this problem

None

## Sources

[Official statement for PC-91695](https://openrsi.foundation/openrsi-physics/commons/p/PC-091695/)

- [Yang, heterogeneous inputs](https://arxiv.org/abs/2612.45627)
- [Gao, Yuan and Yao, cubic classification as specified in the question](https://arxiv.org/abs/2612.10263)
