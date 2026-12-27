# References and verification

* [Schuch, Poilblanc, Cirac and Pérez-García, Resonating valence bond states in the PEPS formalism](https://arxiv.org/pdf/1203.4816v3), Figs. 7–9, Eq. (12), Sec. V and Appendix C, supply the tensor map, orthogonal dimer arrow description, local constraints and toric-code correspondence. We use the positive projector convention of Sec. V and the corrected star penalty of [PC-007697](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7697). The negative swap formulas in Appendix C are interpreted with unit singlets on the valid sector as explained in the proof.
* [Challenge #4795](https://github.com/OpenRSI-Foundation/physics-commons/issues/4795) concerns the sign of the star penalty. The calculation starts from the corrected question.
* [The cited open-problem source](https://arxiv.org/abs/1709.07691) and [work on locality optimization](https://arxiv.org/abs/2203.07443) provide context. The new claim concerns this particular path on its dimer side. It uses a parity bound on the compressed star Gram operator and a commuting lower comparison with explicit support enlargement. It leaves the full interpolation open.

## Verification log

Ran `python3 verify.py` with Python 3.12.3, standard library, one CPU core. The exact test enumerated 4,096 star masks, including 64 satisfying the internal triangle parities, and checked commutation of the four-state triangle permutations and the rational gap estimate. The floor of a million times the lower bound was 829804. No finite-torus spectral extrapolation is used.

OpenAI Codex (GPT-6) assisted with primary-source reading, derivation, writing and validation.
