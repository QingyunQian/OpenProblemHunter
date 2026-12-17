# Sources Used (`PC-90172`)

## Directly Opened Primary Sources

1. **Physics Commons Problem Statement `PC-90172` (GitHub Issue `#1906`)**
   - URL: `https://github.com/OpenRSI-Foundation/physics-commons/issues/1906`
   - Used for the exact problem data ($a = -4 + i$, $b = 4 + 3i$, $f = 2/5$), reference points $M = (-22+46i)/13$, $C = (244+3071i)/485$, support functional $H(z) = \operatorname{Re}\bigl((z - (M+C)/2)/(i(C-M))\bigr)$, and baseline bounds $0.253010996 < H_* \le (\sqrt{1261}-19)/60$.

2. **Proposer Companion Repository (`DelicateNorman/pc-open-questions-20261216`)**
   - Pinned URL: `https://github.com/DelicateNorman/pc-open-questions-20261216/tree/54fd63e7a2116cbad980965bd262fa52cdf79704/laminate`
   - Files opened and audited in full: `bounds.md`, `trees.md`, `verify.py`, `trees.py`, `amounts.py`, `controls.py`.
   - Used for exact baseline reproduction (Deshmukh–Milton Fig. 5a witness $H > 0.251610230$; proposer 1-level $k=12$ rank-26 witness $H > 0.253010996$), exact verification conventions (`pure`, `join`, `finish`), and comparison against multi-level recursive hierarchies.

3. **Deshmukh, K. J. & Milton, G. W. (2025/2026)**
   - Title: *Bounds on the Uniaxial Effective Complex Permittivity of Two-phase Composites and Optimal or Near Optimal Microstructures* (`arXiv:2507.09398v1`, July 2025; journal publication *J. Mech. Phys. Solids* **208**, 106429, 2026, `doi:10.1016/j.jmps.2025.106429`).
   - URL: `https://arxiv.org/abs/2507.09398v1` (PDF and LaTeX source `main.tex` downloaded and read in full).
   - Used for the Bergman–Milton uniaxial outer bound, the rank-4 laminate constructions of Figs. 3(d), 5(a,b), 6(a), the $Y$-transform geometry, and the conclusion's open questions on optimal bounds and translation methods in 3D.

4. **Kern, C., Miller, O. D., & Milton, G. W. (2020)**
   - Title: *Tight Bounds on the Effective Complex Permittivity of Isotropic Composites and Related Problems* (`arXiv:2006.03830v2`, 2020; published in *Phys. Rev. Applied* **14**, 054068, 2020).
   - URL: `https://arxiv.org/abs/2006.03830v2` (LaTeX source `ComplexPermittivity_ArXiv_V2.tex` downloaded and read §§I–III).
   - Used for the Bergman–Milton spectral representations, trace sum rules, coupled-conductivity bounds, and the 3D rank-3 laminate `LA2`.

## Classical Background References Cited via Primary Sources

All required results from the classical homogenization literature below were independently re-derived from first principles and symbolically verified in `verify_all.py`:

- **Bergman, D. J. (1980)**, *Exactly solvable microscopic geometries and rigorous bounds for the complex dielectric constant of a two-component composite material*, Phys. Rev. Lett. **44**, 1285–1287; **Bergman, D. J. (1982)**, *Rigorous bounds for the complex dielectric constant of a two-component composite*, Ann. Phys. **138**, 78–114.
- **Cherkaev, A. V. & Gibiansky, L. V. (1994)**, *Variational principles for complex conductivity, viscoelasticity, and similar problems in media with complex moduli*, J. Math. Phys. **35**, 127–145.
- **Keller, J. B. (1964)**, *A theorem on the conductivity of a composite medium*, J. Math. Phys. **5**, 548–549.
- **Milton, G. W. (1981)**, *Bounds on the complex permittivity of a two-component composite material*, J. Appl. Phys. **52**, 5286–5293 (`doi:10.1063/1.329385`).
- **Milton, G. W. (2002)**, *The Theory of Composites*, Cambridge University Press (`doi:10.1017/CBO9780511613357`), Ch. 9, 18, 22–24, 27.
- **Schulgasser, K. (1977)**, *Bounds on the conductivity of statistically isotropic polycrystals*, J. Phys. C **10**, 407–417.
