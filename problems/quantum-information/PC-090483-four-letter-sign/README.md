# PC-90483 · Depolarizing hashing exclusion through 0.15343

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For independent depolarizing noise of total nonidentity probability $0<p\le0.15343$, any reliable stabilizer family with generating weight at most $w$ has
$$
 \limsup k/n\le 1-\frac{H_2(1-p,p/3,p/3,p/3)}
 {1-6\cdot10^{-6}(0.52379)^{w-1}}<1-H_2(1-p,p/3,p/3,p/3).
$$
There is no degree restriction. The finite bound in the proof uses the minimum stabilizer weight at each active site separately. This advances the uniform exclusion from [0.153355](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754) by **0.000075**. It leaves the exact transition, its equality case and the classification for general Pauli channels in [PC-90483](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562) open.

The argument keeps [Yueheng Shi's hybrid process](https://github.com/OpenRSI-Foundation/physics-commons/issues/11537) and the syndrome comparison of [Lyu and He](https://arxiv.org/abs/2612.20408). The new step groups the four-letter sign correction by partitions of the four prior probabilities. This gives a joint rational estimate in two ratios and an interval for the omitted letter. A schedule with a variable combination of the cubic and fifth powers of the posterior sign passes this test even after accounting for live observations created at previous times.

* [Proof](proof.md) includes the signed comparison, the partition identity (5), the sufficient inequality (6), and the sitewise penalty.
* [Certificate](certificate.md) explains the full-interval enclosures and numerical dependencies. A single CPU can run **sh reproduce.sh** with g++ and Python 3. The [wrapper](reproduce.sh) generates the controls, runs the negative control and compares the output byte for byte. It needs no downloaded schedule.
* [C++ prior verification](strong.cpp), [Python integration](integrate.py) and [recorded output](checked.txt) verify the new numerical bounds. The analytical results cited in the proof are separate dependencies.
* [Verification log](log.md) and [dated activity record](trace/README.md) include the intermediate endpoints, a rounding correction and the final replay.
