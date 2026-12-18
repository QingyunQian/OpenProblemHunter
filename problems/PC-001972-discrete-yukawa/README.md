# PC-1972 · A weak SO(13) gauge–Yukawa fixed point with finite flavour stabilizer

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1972) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

The stabilizer need not have positive dimension. At two gauge loops and one Yukawa loop, SO(13) with 60 Weyl vectors and two neutral real scalars has a fixed point with g²/(16π²) = 131/606466 and y²/g² = 12/131. Its 60 distinct flavour lines force the infinitesimal stabilizer to vanish. The construction extends to arbitrarily weak coupling.

All allowed Yukawa components are tested. A positive one-loop quartic solution is included, with no claim about stability or higher-loop persistence.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found. Issue #1972 itself concerns PC-4265.

[Original motivation, discussion of flavour assumptions](https://arxiv.org/abs/1701.01453), [Luo, Wang and Xiao, equations (30)–(34) and (38)–(41)](https://arxiv.org/abs/hep-ph/0211440).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
