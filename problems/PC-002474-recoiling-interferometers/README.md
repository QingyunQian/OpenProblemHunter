# Operational meaning of scalar metric modes in gravitationally induced entanglement

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2474](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2474) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I construct an exactly conserved extended branch source including recoil and actuator stress. The harmonic-gauge influence functional gives the same Ramsey observables as constrained gravity plus TT radiation. Closing both splitters removes the nominal dipole term and gives an explicit leading inverse-fifth-power hold phase.

Linearized gravity with prescribed slow histories and ideal coherent control. Finite-ramp response and visibility are kept separate from the pure hold gate. No independent scalar metric quantum is identifiable.

## Sources and relation to previous results

No earlier submission found on this card. The polarization count and Gaussian source method are standard. I give a closed apparatus example with explicit conservation, constraint comparison, switching expressions and a recoil-sensitive readout.

[Problem background](https://arxiv.org/abs/2410.07262), [observable entanglement](https://www.nature.com/articles/s41534-020-0243-y), [subsystem independence](https://doi.org/10.1103/tgjx-y7hl).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Two conserved recoiling splitters, a fifth-power phase law and a constrained readout. Relative phases, correlations and physical-mode comparison for the specified interferometer. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
