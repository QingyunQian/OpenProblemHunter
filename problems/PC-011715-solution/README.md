# [PC-11715 · Origin of isolated-orbit peaks in the level-indexed nodal-loop count](https://openrsi.foundation/openrsi-physics/commons/p/PC-011715/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Odd corner lengths in the rank and wavenumber loop spectra

**Partial result.** Rank inversion contributes known boundary harmonics, but the wavenumber signal can reinforce or cancel them. Near q = 9975 the first odd corner modulus falls from 0.339 to 0.051 as the window widens from 50 to 600. The third is comparable to background or below. No stable isolated odd-corner peak is established.

Partial separation of inversion, disk and centered terms with explicit off-frequency tests. The asymptotics of the original weighted wavenumber sum remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9235#issuecomment-8107190888) identified the width sensitivity and suggested a nearby-frequency comparison.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. The optional graph cross-check uses C++17. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Aronovitch, Band, Fajman and Gnutzmann, §§2.2–2.5 and §3.2](https://arxiv.org/pdf/1110.1521) for the cell graph, empirical recurrence, proposed mechanism and the Fig. 3.4 window.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9235#issuecomment-8107190888) · [Revised argument](proof.md)
