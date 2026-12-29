# Work log and reproduction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [main argument](README.md) gives the finite length obstruction by shifting a binary space seven times and detecting the extra dimensions by column quotients. The [product argument](schur.md) gives necessary ranks for pure-Z stabilizers. The [spectral argument](weighted.md) turns the same quotient estimates into a bound with separate costs on two sets of coordinates. All proofs concern the [fixed-gate model](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548). The existence question remains open here.

## Prior work

* [#3989](https://github.com/OpenRSI-Foundation/physics-commons/issues/3989) and [#13075](https://github.com/OpenRSI-Foundation/physics-commons/issues/13075) give obstructions using short generator flips and the binary moment test. The length results here apply without a short-flip assumption.
* [Zhang and Liu](https://arxiv.org/abs/2612.29978) supply the comparison with exact detection lengths and the generic diagonal idea. [Wu, Lin and Cheng](https://arxiv.org/abs/2611.04964) and [Kuehnke and Eisert](https://arxiv.org/abs/2612.16818) discuss the setting of general encodings and the CSS reduction respectively.
* For product dimensions see [Mirandola and Zémor](https://arxiv.org/pdf/1501.06419#page=7). For the spectral ball method see [Navon and Samorodnitsky](https://arxiv.org/abs/math/0702425) and [Iceland and Samorodnitsky](https://arxiv.org/abs/1402.5051). The use of a path of pairs to obtain the weighted graph code and its sparse parity checks is given in [the weighted proof](weighted.md).

## Verification

Run the following from this directory with Python 3.12.3, without third-party dependencies.

```sh
python3 -IB -Werror check_ranks.py > /tmp/pc90433-ranks.out
cmp ranks.txt /tmp/pc90433-ranks.out
python3 -IB -Werror check_weighted.py > /tmp/pc90433-weighted.out
cmp weighted.txt /tmp/pc90433-weighted.out
```

The first script checks 38 finite codes. Its extension-field ranks are ranks at specializations. The generic proof instead uses an order of poles and a quotient of columns. The second script bounds the two logarithm and square-root expressions by rational arithmetic and checks 1,536 finite cases of the weighted adjacency and its projection to cosets. These are diagnostics for the analytic proof. There is no official checker. See the [dated record](trace/README.md) for the scope of the tests.
