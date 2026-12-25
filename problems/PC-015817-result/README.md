# PC-15817 · Every local quench admits exact exponentially splitting branch trees under the pairwise gate tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Genericity of complexity-defined branching in isolated chaotic many-body dynamics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15817)

**Full solution**. Existence, typicality and exponential proliferation under the two stated proxies with explicit weight cutoffs. The split schedule is not identifiable by those tests.

For every initial vector and every uniformly bounded local Hamiltonian, including chaotic ensembles, I construct a tree with exact parentage, $`K^s`$ equal-weight descendants after $`s`$ splits and a gate gap linear in $`N`$ throughout a time interval of order $`N`$. Success probability is one. Even with a fixed positive weight cutoff one can force any fixed number of rounds. This is a degeneracy of the existential test.

These are mathematical decompositions. Their selection can be very expensive and the components can have interference detectable collectively. This does not predict the growth rate of uniquely selected physical records or assert that a diverging number of components can each have a fixed positive weight.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
