# PC-90652 · The sharp leading upper bound on both canonical BKT response thresholds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The leading BKT transition temperature of the dilute two-dimensional hard-core Bose gas](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90652)

**Partial result**. The high-temperature side of the stated threshold problem, with the hard core, periodic twists and the joint canonical limit in the question.

Set $`D=|\log(na^2)|`$ and $`A=\log D`$. For all sufficiently dilute parameters both thresholds are at most $`4\pi n/(A-3\log A-6)`$. Above this bound the finite-volume helicity modulus vanishes exponentially in the side length up to polynomial factors. In particular the requested normalized limsup is at most one.

No positive-stiffness lower bound, low-temperature interval, jump or transition-temperature equality is claimed. The exponential rate can depend on the fixed density, radius and temperature.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
