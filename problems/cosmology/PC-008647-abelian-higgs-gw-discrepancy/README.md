# PC-8647 · A revised critical-string spectrum and a normalization-independent shape test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008647/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15476#issuecomment-8232580110) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4c832a8baca302307a02270c469b087f29f87807/problems/cosmology/PC-008647-abelian-higgs-gw-discrepancy)

**Partial result.** The re-extracted critical black curve peaks near k/mₛ=0.35. At .55, .70 and 1.00 its values are about .00219, .00158 and .000825. On nine sampled points the optimized one-template discrepancy is .2082, versus .04946 for an adjustable two-component example.

A shape diagnostic only. The decomposition into thin-string motion, core motion, bound modes and other sources remains unidentifiable from this test.

I redigitized the black line, optimized the normalization analytically, and withdraw the origin fractions, parameter-free claim and former numerical fits.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py FILE where FILE is the cited v2 PDF. Requires NumPy, pdftocairo, g++ and the retained verify_all.py and src/bps_modes.cpp. The SVG parser checks the path type and axis order. [Output](test.txt).

## Sources

- Z. Zhao, L. Bian, and J. Shu, Testing Nambu-Goto approximation of cosmic string by lattice field simulations (2025/2026), https://arxiv.org/abs/2507.00685
- S. Alameda-Calvo, J. C. Aurrekoetxea, J. J. Blanco-Pillado, A. Garcia Martin-Caro, and J. M. Queiruga, Worldsheet Effective Theory of Abelian-Higgs Cosmic Strings beyond Nambu-Goto (2026), https://arxiv.org/abs/2611.26013
- J. Baeza-Ballesteros, E. J. Copeland, D. G. Figueroa, and J. Lizarraga, Gravitational wave and particle emission from a cosmic string loop: local case (2025), https://arxiv.org/abs/2408.02364
- A. Dimitriou, D. G. Figueroa, P. Simakachorn, and B. Zaldivar, Cosmic string gravitational wave backgrounds at LISA: I, JCAP 05 (2026) 037, https://arxiv.org/abs/2508.05395
- D. G. Figueroa, M. Hindmarsh, J. Lizarraga, and J. Urrestilla, Irreducible background of gravitational waves from a cosmic defect network, Phys. Rev. D 102, 103516 (2020), https://arxiv.org/abs/2007.03337
- M. Hindmarsh, J. Lizarraga, J. Urrestilla, D. Daverio, and M. Kunz, Scaling from gauge and scalar radiation in Abelian Higgs string networks, Phys. Rev. D 96, 023525 (2017), https://arxiv.org/abs/1703.06696
- M. Hindmarsh, J. Lizarraga, A. Urio, and J. Urrestilla, Loop decay in Abelian-Higgs string networks, Phys. Rev. D 104, 043519 (2021), https://arxiv.org/abs/2103.16248
- D. Matsunami, L. Pogosian, A. Saurabh, and T. Vachaspati, Decay of Cosmic String Loops Due to Particle Radiation, Phys. Rev. Lett. 122, 201301 (2019), https://arxiv.org/abs/1903.05102
- J. J. Blanco-Pillado, D. Jimenez-Aguilar, J. Lizarraga, A. Lopez-Eiguren, K. D. Olum, A. Urio, and J. Urrestilla, Nambu-Goto dynamics of field theory cosmic string loops, JCAP 05 (2023) 035, https://arxiv.org/abs/2302.03717

Text and data CC BY 4.0. Code Apache-2.0.
