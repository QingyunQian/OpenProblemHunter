# PC-11484 · A dimension-free dissipation floor above 2.47031 for the reversible renewal benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp lower bound on microscopic dissipation from the full law of an instantaneously lumped Markov trajectory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11484)

**Partial result**. I address the unrestricted full-law infimum. I give a convergent exact-statistics procedure, an all-model joint boundary and internal cost certificate and sharp leading behavior for the renewal family near equilibrium. General finite attainment remains open.

For the time-symmetric benchmark $`P_{1/20}`$ I obtain $`V>2.4703129796`$, compared with the published floor 0.1025 and the upper example below 2.736108. For $`0<q<1`$ the floor is $`[2(1-q)\log(1/q)+2(1-q)^2/(1+q)]/3`$. The observed path irreversibility is zero throughout this family.

The convergence argument has no general error modulus and uses exact observable coefficients. The dissipation interval is rigorous given the cited upper example. The displayed lower endpoint is my own analytic result and does not rely on the numerical search behind that example.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
