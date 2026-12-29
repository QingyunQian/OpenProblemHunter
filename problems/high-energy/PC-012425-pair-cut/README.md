# PC-12425 · A real-momentum quantization condition retaining both crossed four-body cuts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012425/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Keep the pair relative momentum on both sides and eliminate the retained four-body block only after box discretization. This gives a quantization condition and an infinite-volume scattering map, including explicit lower channels. The two crossed time orders recover the $N\pi$ branch point $s_2=M^2+2m^2$. The construction trades on-shell parametrization for a larger system of matched, off-energy-shell kernels.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Hansen, Romero-López and Sharpe, Finite-volume formalism for Nππ at maximal isospin](https://arxiv.org/abs/2509.24778), especially Section 4, Figure 2 and Appendix B, identify the cut and restrict the on-shell projection.
* [Three-particle scattering amplitudes from lattice QCD](https://arxiv.org/abs/2601.04147), Section 3.4, discusses the obstruction. [Coupled two- and three-particle formalism](https://arxiv.org/abs/1701.07465) gives background on treating open lower channels.
* [On the equivalence of left-hand-cut and three-body formalisms](https://arxiv.org/abs/2609.02840) addresses the distinct particle–bound-state version.
* [Unitary transformations in quantum field theory and bound states](https://arxiv.org/abs/nucl-th/0102037) and [Haag–Ruelle scattering theory in Dybalski and Gérard](https://arxiv.org/abs/1308.5187) give background on standard tools used in the construction.
* The finite-block identities are exact. Replacing the omitted-channel sums uses the stated massive EFT assumptions order by order. The approach does not assume a convergent expansion for nonperturbative QCD.

Text and data CC BY 4.0. Code Apache-2.0.
