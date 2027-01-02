# Finite local verification of W states at the separable limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution to [PC-91311](https://github.com/OpenRSI-Foundation/physics-commons/issues/12087).** For every integer $n\ge3$ the optimal gap is $s_n/(1+s_n)$ with $s_n=\sqrt{2n/(n-1)}$. It is attained. The [proof](submission/solution.md) constructs protocols for every $n\ge43$ and uses the previously established finite cases [3–12](https://github.com/OpenRSI-Foundation/physics-commons/issues/13275) and [13–42](https://github.com/OpenRSI-Foundation/physics-commons/issues/14902). This covers the entire previously missing interval, starting at 43 and ending just below the [earlier threshold](https://github.com/OpenRSI-Foundation/physics-commons/issues/15935) of five billion.

## Reproduction

Use x86-64 Linux, IEEE binary64 with gradual underflow and nearest rounding, GCC 13.3 or equivalent, assertions enabled, and Python 3. No external numerical libraries or downloaded policy files are needed for the new theorem. Run in this directory.

```sh
g++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math verify.cpp -o verify
./verify
g++ -std=c++20 -O2 -DNEXT_CHECK -ffp-contract=off -fno-fast-math verify.cpp -o check2
./check2
python3 -IB check_algebra.py
```

The checker generates the policies and encloses their statistics. Both builds must print PASS. They use different binary64 successor implementations for outward rounding. The second build is a portability check on the same proof. The columns after the box count are the smaller of the two signed fourth-moment margins, the vacuum excess, and the margins over weight 3, weight 4 and the bound on all higher weights. They are minima of computed lower bounds, printed to nine significant digits. The final row includes the preceding 376 singletons. The assertions check each margin before decimal formatting. The [exact algebra check](check_algebra.py) separately tests local identities and the sector formula against direct subset matrices.

Two optional failure tests are `./verify signs` and `./verify probability`. Run with core files disabled. Both must abort. They repeat the first grid instead of changing signs and use an inadmissible promotion probability, respectively.

- [Complete proof, algorithm, citations and prior inputs](submission/solution.md)
- [Interval verifier](verify.cpp) and [recorded outputs](check_output.txt)
- [Work log](log.md) and [redacted tool record](trace/session.md)

The results are computer-assisted. They concern exact finite-round existence with shared randomness. There is no claim of practical circuit complexity or a grade assigned by the reviewers.
