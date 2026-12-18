# Rate dependence of stress and strain propagation from one shear transformation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1907](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1907) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a specified driven amorphous layer I derive the complete tensor response and explicit radial and angular shear kernels. Rate changes the direct stress envelope and the permanent strain spectrum differently.

An effective small-strain material with independently calibratable Poisson renewal and substrate drag. This is a conditional material prediction, not a measurement on an atomistic specimen.

## Sources and relation to previous results

No earlier submission found. Starting from the diffusive regime studied by Puosi, Rottler and Barrat, I give a matched intervention, a rate-dependent renewal closure and distinct stress and strain predictions.

[Single-event elastic response](https://arxiv.org/abs/1402.1474), [plastic response](https://arxiv.org/abs/1606.08745).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A rate-resolved direct shear-transformation kernel with a renewal length. Space, direction, time and rate dependence for a stated material and preparation, separating cascade and loading contributions. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
