# Partial result: Passive three-dimensional focal Jones metric on finite resolved plane-wave ports

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1550](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1550) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim (Partial result):** On a **finite set of resolved equal-flux plane-wave ports** (four ports in the worked example) with focal map $E(0) = Fa$ and invertible focal Gram matrix $G = FF^\dagger$, a $3 \times 3$ **focal compression $J$** ($Fa' = JFa$) admits a passive linear realization on every incident spectrum of those modes exactly when $J^\dagger G^{-1} J \le G^{-1}$ (and lossless iff $J G J^\dagger = G$). We classify lossless retarders and metric-orthogonal idempotent polarizers, synthesize them via ideal universal linear optical networks (mode sorters, lossless Givens couplers, and dump ports), and demonstrate a transverse-to-longitudinal swap saturating the axial intensity bound ($36/25$ at $s = 3/5$).

**Scope limitation & open parts (`PC-1550`):**
1. $J$ fixes only the $3 \times 3$ electric field transformation at the **single observation point** $r = 0$ on the chosen finite resolved plane-wave ports, **not** the element's full spatial/angular input-output transfer map across modes.
2. Synthesis assumes **ideal universal linear optical networks** (mode sorters, lossless multiport couplers, and dump ports).
3. **No continuous-aperture class, physical polarizing element, or simulated/measured electromagnetic demonstration** is constructed here; those parts of `PC-1550` remain **open**.

The example uses four equal-flux angular ports and checks independent input polarizations. The theory permits coherent mode mixing and dark outputs. It reduces to ordinary two-component Jones optics on the collimated bright subspace.

## Sources and relation to previous results

No prior submission found for this card. The target here is realization of linear actions with a power constraint.

[Nonparaxial polarization geometry](https://arxiv.org/abs/2008.02720) and [generalized polarization matrix approach](https://arxiv.org/abs/2505.16541) for the polarization background.

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: sharp focal power metric for $3 \times 3$ focal compressions $J$ on a finite set of resolved equal-flux plane-wave ports assuming ideal linear-optical networks (`continuous apertures`, `physical polarizing elements`, and `full-mode / simulated or measured demonstrations` remain open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
