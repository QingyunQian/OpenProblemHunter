# PC-15819 · Haar saturation loses the positive branch gap with doubly exponentially high probability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Fate of a complexity-defined branch pair after complexity saturation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15819)

**Full solution**. A Haar pair theorem, a specified random nearest-neighbor circuit ensemble at exponential times, and the stationary limit for independent local Haar gates. Tolerance is fixed strictly between zero and one half.

With probability at least $`1-C\exp[-c(1-2\epsilon)^2 2^N]`$ the interference cost is no larger than the distinguishability cost. Both are exponentially large. The proof compares the two thresholds without assuming matching leading constants in circuit counting.

The finite-time example uses correlated gate choices in a compiled random circuit. For the ordinary independent nearest-neighbor walk I give the late-time limit without a mixing-time estimate. No claim is made about the typical size of a negative gap.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
