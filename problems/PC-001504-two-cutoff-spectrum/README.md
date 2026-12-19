# A two-cutoff certificate in spacetime dimensions three and four (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1504](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1504) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For the first gap with V=0.1+0.02 x_d on a unit sphere, the coupled two-cutoff calculation now evaluates e_K, M and eta_N and checks the resulting enclosure against an independent rational bracket for the infinite harmonic problem. I add a parity-resolved residual bound. At the largest tested Fock cutoff its numerical interval has width below 4e-6 in each dimension.

The original script only treated one oscillator. I retain this as a separate regression and add all constant and degree-one harmonics, four Fock cutoffs and checks on both retained energies. The original a priori bounds are very loose. I derive the sharper residual estimate in the proof. The independent reference bracket uses rational arithmetic. The Ritz tests use floating point and do not certify rounding. The result remains Gaussian, with no claim for an interacting QFT.

## Sources and relation to previous results

No earlier submission found on PC-1504. Builds on:
- M. Hogervorst, S. Rychkov, and B. C. van Rees, *A cheap alternative to the lattice?*, Phys. Rev. D **91**, 025005 (2015), [arXiv:1409.1581](https://arxiv.org/abs/1409.1581), Sec. 6.
- [Hamiltonian truncation background](https://arxiv.org/abs/2003.00018).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision withdrew the full-solution framing, recast the submission as a partial result (rigorous error-certified Gaussian benchmark), and explicitly credited Hogervorst, Rychkov & van Rees (`arXiv:1409.1581`, Sec. 6).

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
