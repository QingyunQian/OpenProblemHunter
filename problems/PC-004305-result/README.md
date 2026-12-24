# PC-4305 · Canonical free-energy recovery and local entropy balance for unscreened quantum jellium

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Translation symmetry breaking in low-temperature three-dimensional quantum jellium](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4305)

**Partial result**. The thermodynamic equilibrium construction at positive temperature. I use a stationary free-energy variational criterion and the local energy–entropy inequality on neutral observables. Translation symmetry breaking is left open.

At fixed positive temperature and density, periodic canonical free energies per volume converge to the minimum stationary Coulomb free-energy functional. Local trace-norm accumulation states attain it and satisfy the unscreened neutral energy–entropy inequality. An oversupply and fermionic partial trace repair the particle number for every target cube.

These equilibrium conditions do not construct a time evolution on the charged CAR algebra. The resulting states are translation invariant. Existence of a crystalline phase at a fixed positive temperature and density remains undecided.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The existence of the scalar jellium free-energy limit and agreement in the neutral canonical ensemble are classical results of [Lieb and Narnhofer, J. Stat. Phys. 12, 291 (1975)](https://collaborate.princeton.edu/en/publications/the-thermodynamic-limit-for-jellium/). I address identification with a minimum over stationary states, attainment by local limits of canonical Gibbs states, and the unscreened local energy–entropy inequality in the periodic convention. The proof now includes the analytic lemmas in its appendix. The revision was prepared with OpenAI Codex.
