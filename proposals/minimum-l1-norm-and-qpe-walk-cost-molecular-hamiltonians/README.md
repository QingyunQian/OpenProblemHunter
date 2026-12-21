# Certified minimum QArena chemfactor walk score for FeMoco and three other pinned Hamiltonians

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

The primary target is the least accepted integer score for the QArena chemfactor instance chem-femoco54 (54e/54o). The same optimization on chem-p450 (63e/58o), chem-ru-xviii (64e/56o) and chem-fe4s4 (54e/36o) gives three independent extensions.

Use exactly the [chemfactor specification](https://qarena.ai/b/chemfactor) and its distributed verifiers/chemfactor.py rule set in effect on 21 December 2026, including PINS and matching FCIDUMP bytes. The domain is the union of its three accepted representations DF, THC and DFTHC. Adopt the entire file schema, rank and size restrictions, symmetry shift, tensor reconstruction, full-Fock residual certificate at 0.010 Ha, nuclear norms, normalization and integer walk-cost formulas (including register rounding and QROAM choices) for each format. No hybrids or alternative walk oracles. Minimize the verifier's integer ceiling of $\lambda C_{\rm walk}$, not the bare normalization. Identify the verifier and instance hashes with every claim. Later rule changes define a different optimization.

## Best known result

Reported historical 10 mHa comparison scores (19 December) are 1,444,933, 3,097,132, 2,275,476 and 540,544 respectively. A target improvement must also beat any lower accepted score for the same pinned rules at submission.

For context a sector operator-norm approximation of error $\epsilon$ allows a lower bound of the exact unshifted sector spectral half-width minus $\epsilon$ on any centered block normalization. This follows by testing both extremal eigenvectors and optimizing the scalar center. Cortes et al.'s 38.8 and 49.9 Ha are variational fixed-spin estimates, not those exact full electron-number widths. The separate-term additive FeMoco bound noted in review is about 45.9 Ha with at most 0.010 Ha compression allowance, already incompatible with seeking 38.8 Ha in that convention. Deka–Zak Table 1 gives squared Frobenius residuals. The review's conversion in that integral convention gives nuclear-norm certificate values at least about 208 and 90 mHa. Their 57.9 and 82.8 Ha are comparisons under another accuracy criterion. Failure of one sufficient certificate alone does not imply a physical error that large.

## Why it matters

A low coefficient norm can require a slower walk. Fixing the hardware cost and error certificate makes this a comparison of complete block encodings on the same molecular input.

## How an answer can be checked

For an exact answer supply an accepted file, the reproducible verifier report and a lower bound excluding every smaller integer score in all three formats. A strictly improved passing file establishes an upper bound only. Synthetic Fock-space and QROAM checks in the package do not stand in for a benchmark verdict.

## Sources

- M. Reiher, N. Wiebe, K. M. Svore, D. Wecker, and M. Troyer, *Elucidating reaction mechanisms on quantum computers*, Proc. Natl. Acad. Sci. U.S.A. **114**, 7555–7560 (2017), https://doi.org/10.1073/pnas.1619152114, https://arxiv.org/abs/1605.03590.
- V. von Burg, G. H. Low, T. Häner, D. S. Steiger, M. Reiher, M. Roetteler, and M. Troyer, *Quantum computing enhanced computational catalysis*, Phys. Rev. Research **3**, 033055 (2021), https://doi.org/10.1103/PhysRevResearch.3.033055, https://arxiv.org/abs/2007.14460; integral dataset Zenodo 4769113, https://doi.org/10.5281/zenodo.4769113.
- J. Lee, D. W. Berry, C. Gidney, W. J. Huggins, J. R. McClean, N. Wiebe, and R. Babbush, *Even more efficient quantum computations of chemistry through tensor hypercontraction*, PRX Quantum **2**, 030305 (2021), https://doi.org/10.1103/PRXQuantum.2.030305, https://arxiv.org/abs/2011.03494.
- J. J. Goings, A. White, J. Lee, C. S. Tautermann, M. Degroote, C. Gidney, T. Shiozaki, R. Babbush, and N. C. Rubin, *Reliably assessing the electronic structure of cytochrome P450 on today's classical computers and tomorrow's quantum computers*, Proc. Natl. Acad. Sci. U.S.A. **119**, e2203533119 (2022), https://doi.org/10.1073/pnas.2203533119, https://arxiv.org/abs/2202.01244.
- I. Loaiza, A. Marefat Khah, N. Wiebe, and A. F. Izmaylov, *Reducing molecular electronic Hamiltonian simulation cost for Linear Combination of Unitaries approaches*, Quantum Sci. Technol. **8**, 035019 (2023), https://doi.org/10.1088/2058-9565/acd577, https://arxiv.org/abs/2208.08272.
- I. Loaiza and A. F. Izmaylov, *Block-Invariant Symmetry Shift: Preprocessing technique for second-quantized Hamiltonians to improve their decompositions to Linear Combination of Unitaries*, J. Chem. Theory Comput. **19**, 8201–8217 (2023), https://doi.org/10.1021/acs.jctc.3c00912, https://arxiv.org/abs/2304.13772.
- D. Rocca, C. L. Cortes, J. F. Gonthier, P. J. Ollitrault, R. M. Parrish, G.-L. Anselmetti, M. Degroote, N. Moll, R. Santagati, and M. Streif, *Reducing the runtime of fault-tolerant quantum simulations in chemistry through symmetry-compressed double factorization*, J. Chem. Theory Comput. **20**, 4639–4653 (2024), https://doi.org/10.1021/acs.jctc.4c00352, https://arxiv.org/abs/2403.03502.
- C. L. Cortes, D. Rocca, J. F. Gonthier, P. J. Ollitrault, R. M. Parrish, G.-L. R. Anselmetti, M. Degroote, N. Moll, R. Santagati, and M. Streif, *Assessing the query complexity limits of quantum phase estimation using symmetry-aware spectral bounds*, Phys. Rev. A **110**, 022420 (2024), https://arxiv.org/abs/2403.04737.
- S. Patel, A. S. Brahmachari, J. T. Cantin, L. Wang, and A. F. Izmaylov, *Global Minimization of Electronic Hamiltonian 1-Norm via Linear Programming in the Block Invariant Symmetry Shift (BLISS) Method* (2024), https://arxiv.org/abs/2409.18277.
- K. Deka and E. Zak, *Simultaneously optimizing symmetry shifts and tensor factorizations for cost-efficient Fault-Tolerant Quantum Simulations of electronic Hamiltonians* (2024), https://arxiv.org/abs/2412.01338 (Table 1).
- A. Caesura, C. L. Cortes, W. Pol, S. Sim, M. Steudtner, G.-L. R. Anselmetti, M. Degroote, N. Moll, R. Santagati, M. Streif, and C. S. Tautermann, *Faster quantum chemistry simulations on a quantum computer with improved tensor factorization and active volume compilation*, PRX Quantum (2025), https://doi.org/10.1103/yngp-5fpm, https://arxiv.org/abs/2501.06165.
- G. H. Low, R. King, D. W. Berry, Q. Han, A. E. DePrince III, A. White, R. Babbush, R. D. Somma, and N. C. Rubin, *Fast quantum simulation of electronic structure by spectrum amplification*, Phys. Rev. X **15**, 041016 (2025), https://doi.org/10.1103/pb2g-j9cw, https://arxiv.org/abs/2502.15882; integral dataset Zenodo 17066718, https://doi.org/10.5281/zenodo.17066718.
- N. C. Rubin, G. H. Low, and A. E. DePrince III, *Near-frustration-free electronic structure Hamiltonian representations and lower bound certificates*, J. Chem. Theory Comput. (2026), https://doi.org/10.1021/acs.jctc.6c00318, https://arxiv.org/abs/2602.05069.
- T. Losey, J. Z. Williams, A. Mishra, J.-X. Zhu, and Y. Zhang, *Quantum resource trade-offs of mixed sparse single and double factorization for qubitization-based phase estimation* (2026), https://arxiv.org/abs/2611.05603.
- Live certified block-encoding walk-cost benchmark record: QArena `chemfactor` leaderboard (FeMoco: `1,444,933`; P450: `3,097,132`; `[4Fe-4S]`: `540,544`; Ru XVIII: `2,275,476`, accessed December 19, 2026), https://qarena.ai/b/chemfactor.
- [QArena chemfactor rules and verifier distribution](https://qarena.ai/b/chemfactor) and [Deka and Zak, Table 1](https://arxiv.org/abs/2412.01338).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
