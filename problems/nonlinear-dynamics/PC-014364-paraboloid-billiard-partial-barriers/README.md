# PC-14364 · An explicit lateral-cap identity for a product-wall turnstile

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014364/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15349#issuecomment-8230398344) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c14f84c6e9b105b290ca0201930465ae01d543e7/problems/nonlinear-dynamics/PC-014364-paraboloid-billiard-partial-barriers)

**Partial result.** Under a product-wall hypothesis the cap contribution to the signed volume is [A ΔW/2] at the endpoints. The archived 2:1:1 integral 5.91754×10⁻⁴ per branch is a truncated action-gap diagnostic only.

Conditional geometric identity. The ambient billiard has not been shown to admit the required wall fibration. No transition out of the 22:0:7 layer is attributed to a constructed barrier.

I remove the extra half integral in the earlier check, specify the extra cap hypotheses, and withdraw the cutoff-independent and observed-transport claims. The junction mechanism and former Theorem 2 remain conjectural.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 cap.py for exact integration-by-parts examples with nonzero caps. See [output](check.txt). The truncated diagnostic is identified by Section 6 of verification_output.txt and the matching block in paraboloid_flux_suite.cpp.

## Sources

- M. Firmbach, S. Lange, R. Ketzmerick, and A. Bäcker, "3D billiards: Visualization of regular structures and trapping of chaotic trajectories", Phys. Rev. E 98, 022214 (2018), https://arxiv.org/abs/1805.06823, https://doi.org/10.1103/PhysRevE.98.022214
- M. Firmbach, A. Bäcker, and R. Ketzmerick, "Partial barriers to chaotic transport in 4D symplectic maps", Chaos 33, 013125 (2023), https://arxiv.org/abs/2210.09863, https://doi.org/10.1063/5.0130682
- M. Firmbach, "Chaotic transport and partial barriers in 4D symplectic maps", PhD dissertation, Technische Universität Dresden (2020/2021), https://d-nb.info/1231917393/34
- R. S. MacKay, J. D. Meiss, and I. C. Percival, "Transport in Hamiltonian systems", Physica D 13(1-2), 55-81 (1984), https://doi.org/10.1016/0167-2789(84)90270-7
- J. D. Meiss, "Symplectic maps, variational principles, and transport", Rev. Mod. Phys. 64, 795-848 (1992), https://doi.org/10.1103/RevModPhys.64.795
- H. E. Lomelí and J. D. Meiss, "Resonance zones and lobe volumes for volume-preserving maps", Nonlinearity 22(8), 1761-1789 (2009), https://doi.org/10.1088/0951-7715/22/8/001
- M. Richter, S. Lange, A. Bäcker, and R. Ketzmerick, "Visualization and comparison of classical structures and quantum states of four-dimensional maps", Phys. Rev. E 89, 022902 (2014), https://arxiv.org/abs/1307.6109, https://doi.org/10.1103/PhysRevE.89.022902
- J. D. Meiss, "Thirty years of turnstiles and transport", Chaos 25, 097602 (2015), https://doi.org/10.1063/1.4915831
- F. Onken, S. Lange, R. Ketzmerick, and A. Bäcker, "Bifurcations of families of 1D-tori in 4D symplectic maps", Chaos 26, 063124 (2016), https://arxiv.org/abs/1602.04658
- S. Lange, A. Bäcker, and R. Ketzmerick, "What is the mechanism of power-law distributed Poincaré recurrences in higher-dimensional systems?", EPL 116, 30002 (2016), https://arxiv.org/abs/1609.07977
