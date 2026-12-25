# PC-14184 · A conditional velocity-cap criterion for saddle and pole ordering in quasiparticle ladders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do sharp fermionic quasiparticles rule out a maximal Gu–Kitaev scrambling front?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14184)

**Partial result**. Sufficient assumptions for a symmetrizable velocity ladder. Whether sharp quasiparticles alone guarantee the ordering in the named microscopic systems remains open.

Uniform loss dominance in a fixed cap of fastest velocities gives $`|p_s|<|p_1|`$ under the stated spectral hypotheses. An extension below allows unbounded diagonal loss. Neither family in the question is verified. The reversed ordering uses a two-velocity effective ladder tuned to $`b=T`$ with no microscopic realization. It gives no counterexample in the target class.

The reverse-order example is at the effective ladder level. I do not assert that its vertices arise in a particular unitary microscopic metal. The theorem identifies additional sufficient information and does not classify all microscopic models using the one-particle spectrum.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
