# Physical origin of the noise in objective-collapse dynamics

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-318) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

The same prepared pointer stream links static localization, the acceleration cross-spectrum and dipole radiation. I derive the stationary renewal generalization for variable layer durations. The normalized spectrum determines a size-biased duration moment, and exact spectral zeros require a common lattice of dwell times.

I withdraw the full-solution claim. The gain, spatial scale and clock statistics are free. Sequential meters, conditioning on actual environmental variables and the colored radiation factor are prior work. The model-specific content is the joint normalization, the longitudinal sign test and the effect of timing dispersion on the shared zeros. No apparatus-independent source has been identified.

## Sources and relation to previous results

No matching solution issue found. I build on my related #3164 pointer construction and add spatial field records, finite-duration spectrum, and a linked localization, force and radiation test.

[Collapse models](https://arxiv.org/abs/1204.4325), [experimental tests](https://arxiv.org/abs/2203.04231), [related PC-1805 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3164).

[Caves and Milburn](https://doi.org/10.1103/PhysRevA.36.5543), [Gambetta and Wiseman](https://doi.org/10.1103/PhysRevA.68.062104), [Bassi et al., Eq. (227)](https://arxiv.org/pdf/1204.4325).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
