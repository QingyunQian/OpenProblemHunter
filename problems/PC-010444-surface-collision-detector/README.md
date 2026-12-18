# Microscopic derivation of joint arrival time and position at a detecting surface

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-10444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10444) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

Fresh surface cells exchange the excitation through a normal-column average. The clock limit and then the thin-layer limit give the imaginary Robin coefficient $\kappa=m\gamma/\hbar$, with the complete click density and the no-click atom. I prove space-time convergence of the output amplitudes in addition to bulk semigroup convergence.

The detector is a driven collision array with reflecting backing. The horizon tends to infinity after the detector limits. Uniform bin-time randomization gives total variation convergence, while bin-end timestamps give weak time convergence. The calculation makes no universality claim for other detector materials.

## Sources and relation to previous results

No earlier submission found for PC-10444. An emitted-clock construction in one dimension is prior work. Here surface excitations record both coordinates and a form limit handles smooth three-dimensional geometry.

[Absorbing evolution](https://arxiv.org/abs/1912.12057), [derivation problem](https://arxiv.org/abs/2310.01343), [emitted clock detector](https://arxiv.org/abs/2606.01005).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A Hamiltonian surface detector with a controlled joint absorbing-boundary limit. The requested explicit Hamiltonian, record formation and controlled scaling to the joint first-click and survival law. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
