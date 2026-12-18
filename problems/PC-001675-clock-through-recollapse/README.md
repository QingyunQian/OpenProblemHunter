# Boundary-state dependence of the thermodynamic arrow in recollapsing Wheeler–DeWitt cosmology

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1675](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1675) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A one-sided packet in a closed radiation Friedmann constraint with a dispersive perturbation has a strictly increasing reduced entropy through maximum size. I derive the exact spectrum, its semiclassical limit and the change under other boundary or subsystem choices.

An existence model with a stated nonminimal perturbation coupling. It does not impose the same simplicity condition on both small-volume components.

## Sources and relation to previous results

No earlier solution for this card found. I specify the constraint and one-sided data and exhibit order-one entropy change even as the two geometric turning times coalesce.

[Kiefer and Zeh](https://arxiv.org/abs/gr-qc/9402036), [subsystem arrow](https://arxiv.org/abs/2509.07077), [radiation minisuperspace background](https://arxiv.org/abs/0812.5081).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An exact radiation-clock entropy arrow through recollapse. Boundary and subsystem dependence, admissible common orientation and clock matching through recollapse. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
