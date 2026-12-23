# PC-1960 · Two final paths cannot entangle unconditionally but a three-path electron can

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Any two-path final controlled unitary yields a separable electron pair after tracing a previously correlated mediator. I give a two-by-three vacuum displacement protocol with a negative partial-transpose witness at arbitrarily weak nonzero coupling. The distinction is exact for this architecture, with microscope implementation open.

[Read the argument](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1960) · [Research log](log.md)

Run `python3 submission/check.py` from this directory with Python 3.12, NumPy 2.5 and SciPy 1.18 available. See [recorded output](check_output.txt). The analytic scope and remaining questions are stated in the proof. Checks are illustrative unless specified otherwise. No laboratory data are claimed.

Developed with OpenAI Codex (GPT-6) for literature search, derivation, drafting and computation. Text and data CC BY 4.0, code Apache-2.0.

## Extension to noisy transmission

[Matched triangles and the exact one-mode Gaussian boundary](submission/channel.md) give a path-only witness for two three-path electrons across any non-entanglement-breaking one-mode Gaussian channel, starting from an arbitrary independent finite-energy mode. This is a theoretical prediction. Laboratory certification is open.

Run `python3 submission/channel.py` from this directory with the same dependencies. [Expected output](channel_output.txt) includes an independent finite Fock simulation. The [first thermal scan](submission/thermal_scan.py) used a different scaling of the first triangle and witness. Its [output](thermal_scan.txt) is retained for comparison.
