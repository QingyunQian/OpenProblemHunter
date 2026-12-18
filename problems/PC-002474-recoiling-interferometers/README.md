# Two closed splitters in harmonic gauge (Partial Result)

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2474](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2474) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Partial result.** Analyzes two locally closed, exactly conserved recoiling-carriage interferometers in linearized gravity (harmonic-gauge Gupta–Bleuler quantization and equivalence to constraint-plus-TT/Poisson variables), deriving the fifth-power hold phase law $\delta = 24 G m^2 T (a_1^2 - a_0^2)^2 / D^5 + O(G m^2 T a_1^6 / D^7)$ and smooth-ramp radiation suppression $O(\tau^{-4})$.

**Relation to Fragkos, Kopp & Pikovski (`arXiv:2206.00558`, Sec. IV).** Lorentz-gauge quantization with matter-dependent supplementary conditions and its equivalence to a Poisson-gauge description for gravitationally induced entanglement are already discussed in `arXiv:2206.00558` (Sec. IV). Here we write out the harmonic-gauge Gupta–Bleuler steps explicitly for our conserved apparatus source and add the recoiling-carriage fifth-power phase law (exact dipole cancellation) and smooth-ramp TT radiation bound.

## Sources and relation to previous results

No earlier submission found on PC-2474. Builds on:
- V. Fragkos, M. Kopp, and I. Pikovski, *On inference of quantization from gravitationally induced entanglement*, AVS Quantum Sci. **4**, 045601 (2022), [arXiv:2206.00558](https://arxiv.org/abs/2206.00558), Sec. IV.
- [Gravitationally induced entanglement background](https://arxiv.org/abs/1707.06050), [relativistic readout](https://arxiv.org/abs/2112.14764).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. OpenAI Codex assisted with literature review, mathematical development, checks and writing; subsequent revision relabeled the submission as a partial result, expanded the harmonic-gauge Gupta–Bleuler derivation line by line, cited Fragkos, Kopp & Pikovski (`arXiv:2206.00558`, Sec. IV), and added an exact algebraic check of on-shell scalar/longitudinal cancellation in `check.py`.

Run `python3 -O check.py` with Python 3.10 or later (standard library only). The outputs should match `check_output.txt`. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
