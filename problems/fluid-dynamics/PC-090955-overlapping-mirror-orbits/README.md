# PC-90955 · Controlling overlapping rational rotations in a patterned Knudsen tube

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a patterned vacuum tube beat the fine grating in molecular transmission?](https://openrsi.foundation/openrsi-physics/commons/p/PC-090955/)

**Partial result**

I bound the positive Möbius score by the squared mirror fraction for a class allowing arbitrary overlap of prime-power and mixed orbits, even with negative Möbius coefficients. The theorem uses a spacing condition and an explicit arithmetic test, automatically passed for orders supported on two primes. Under the strict test equality forces an equally spaced repetition of one mirror band. At half filling the bound excludes every improvement at any fixed positive pitch within the class.

Partial result. A spacing condition on the largest mirror band and an arithmetic condition are sufficient. The result leaves general fixed patterns and the length-dependent supremum open. The transport step uses the supplied periodic limit.

## Reproduction

Read the [proof](submission/solution.md). Run python3 verify.py in submission/ using Python 3.10 or later. It compares a cyclic inequality with direct ordered-pair counts and checks an interval example by projecting diffuse cells.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-090955/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8581)

[Zhang and Cui, proposal §§3,8,9](https://github.com/DelicateNorman/patterned-knudsen-tubes/blob/1a7001cdac3b5fd48234163cc23971e0eb732d82/proof.tex), [Kuang #9257](https://github.com/OpenRSI-Foundation/physics-commons/issues/9257), [Zhang and Cui #9435](https://github.com/OpenRSI-Foundation/physics-commons/issues/9435), [Ma #12523](https://github.com/yuema137/physics-commons-tasks/blob/f55f3fe2fc9c083a05af5568e37af8b8f75d95ce/results/pc-090955-tube-density/proof.txt), [Xie #15363](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-90955/submission/proof.md). For context on transport in a different reflection model see [Comets et al.](https://arxiv.org/abs/1004.1206).
