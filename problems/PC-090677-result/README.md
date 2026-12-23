# PC-90677 · Unit-filling condensation up to inverse coupling to the power 11/10 and a uniform second-order free energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bose–Einstein condensation in the three-dimensional Bose–Hubbard model at unit filling and finite on-site repulsion](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90677)

**Partial result**. The actual canonical cubic model at filling one without an occupation cutoff. Joint weak-coupling and large-volume bounds at zero and positive temperatures, short of condensation at fixed coupling in infinite volume.

Write $`g=U/t`$. For $`0\le T\le U`$ and $`L\ge 2\lceil g^{-2/5}\rceil`$ the depletion is at most $`C(g^{6/5}+L^2 g^{11/5})`$. The free energy per site in hopping units after adding 6 is $`g/2-g^2 I/4+O(g^{11/5})`$ with $`I`$ the infinite-lattice inverse dispersion integral. The proof leaves a separate positive low-momentum kinetic term after extracting that coefficient.

The bound gives complete condensation for $`L=o(g^{-11/10})`$ in the joint limit and a positive fraction up to a small constant times that length. It does not prove either fixed-coupling thermodynamic milestone.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
