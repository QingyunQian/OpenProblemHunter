# PC-14567 · Spin-resolved all-momentum tests of a proposed six-state manifold at filling 4/3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014567/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13421#issuecomment-8203459379) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/07d8cb3a8c0589e6d4b53749b625cc1b0c5138d1/problems/condensed-matter/PC-014567-kapit-mueller-nass-two-body)

**Partial result.** At N=8 with the same four interactions, changing from flux 1/6 on 6×6 to 1/4 on 4×6 replaces the six lowest singlets by three singlets followed by spin-one levels. The 1/6 dipolar U0=5 case has splitting 0.002420 and exterior gap 0.054094.

These are finite projected-band spectra. I withdraw the size-robust phase identification, the N=4 six-lowest-singlets statement and the gapped-manifold interpretation at flux 1/2.

The new calculations remove the spin-interchange restriction, cover every magnetic momentum at N=8 for both fluxes, and repeat the small-system test at N=4. They confirm the ordering raised in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and g++ with OpenMP. Run python3 -B four.py and python3 -B spin.py. Each extracts the shared C++ engine from verify_all.py, builds a fresh driver in a temporary directory and prints levels, spin and residuals. Compare four.txt and spin.txt. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/1309.4106 (Z. Liu, E. J. Bergholtz, and E. Kapit, Phys. Rev. B 88, 205101 (2013) — poses the NASS nu = 4/3 two-body conjecture in Sec. VII; Table II pseudopotential benchmark)
- https://arxiv.org/abs/1005.3282 (E. Kapit and E. Mueller, Phys. Rev. Lett. 105, 215303 (2010) — exact torus Kapit-Mueller hopping Hamiltonian)
- https://arxiv.org/abs/2110.07245 (T.-S. Zeng and W. Zhu, Phys. Rev. B 105, 125128 (2022) — Eq. (5) exact 2x2 NASS Chern-number matrix)
- https://arxiv.org/abs/2208.08449 (Z. Liu and E. J. Bergholtz — Recent Developments in Fractional Chern Insulators survey)
- https://arxiv.org/abs/cond-mat/9811352 (E. Ardonne and K. Schoutens, Phys. Rev. Lett. 82, 5096 (1999) — original k = 2 NASS state)
- https://arxiv.org/abs/1006.5435 (A. Sterdyniak, N. Regnault, and B. A. Bernevig, Phys. Rev. Lett. 106, 100405 (2011) — PES quasihole counting)
- https://arxiv.org/abs/1204.5423 (T. Grass, B. Julia-Diaz, N. Barberan, and M. Lewenstein, Phys. Rev. A 86, 021603(R) (2012) — continuum torus nu = 4/3 overlaps)
- https://arxiv.org/abs/1205.2169 (S. Furukawa and M. Ueda, Phys. Rev. A 86, 031604(R) (2012) — continuum aspect-ratio stability window and g_{up,dn}/g anisotropy)
- https://arxiv.org/abs/1304.7553 (Y.-H. Wu and J. K. Jain, Phys. Rev. B 87, 245123 (2013) — Abelian composite-fermion vs NASS competition and Table V pseudopotential tuning)
