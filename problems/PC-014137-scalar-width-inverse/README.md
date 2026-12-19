# Reconstructing the scalar potential of early dark energy from cosmological data

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-14137](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14137) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For a single oscillatory well I separate the width measured by the period from the common branch displacement. A second Abel inversion using a hypothetical signed cycle mean recovers that displacement with an explicit stability bound away from the minimum. A one-sign force inequality also limits the integrated slope given endpoint speeds.

I have withdrawn the full claim. I credit the classical expansion, power-law and period results separately. The extra moment clarifies the information missing from dilution data. Its observational accessibility, nuisance-projected constraints and evidence for a plateau remain undetermined.

## Sources and relation to previous results

No matching solution issue found. I combine the resolved scalar identities with a width inversion, an explicit asymmetric degeneracy and a projected feature test.

[Early dark energy review](https://arxiv.org/abs/2302.09032), [flexible reconstruction](https://arxiv.org/abs/2109.14848), [damping tail](https://arxiv.org/abs/2611.27069).

[Starobinsky (1998)](https://arxiv.org/abs/astro-ph/9810431), [Turner (1983)](https://doi.org/10.1103/PhysRevD.28.1243), Landau and Lifshitz, *Mechanics*, 3rd ed., §12.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
