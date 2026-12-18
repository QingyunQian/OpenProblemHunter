# Semiclassical theory of thermalization for genuinely many-body quantum systems

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2228](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2228) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For a nearest-neighbor hyperbolic chain I bound the mean square local eigenstate bias by 1/(2T) in every eigenbasis. The usable averaging window is at least the larger of half the chain and a logarithm of the local Hilbert dimension. The front argument works even at fixed odd on-site dimension.

An isolated discrete-time interacting family with uniform quasienergy benchmark. Density-one and time-averaged results, without an assertion of strong ETH for static Hamiltonians.

## Sources and relation to previous results

No previous solution found. I use torus quantization and the quantum-ergodicity averaging argument with a spatial propagation bound uniform over odd composite dimensions.

[Thermalization review](https://arxiv.org/abs/1712.08790), [many-body semiclassics](https://arxiv.org/abs/2205.02867), [cat lattices](https://arxiv.org/abs/2208.03267).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Two simultaneous local thermalization bounds for a coupled quantum cat chain. Controlled many-body semiclassical thermalization prediction and its joint size dependence for a specified isolated family. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
