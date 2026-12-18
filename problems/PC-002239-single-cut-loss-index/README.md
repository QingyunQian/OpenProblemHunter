# General conditions for robustly quantized physical observables from non-Hermitian topological invariants

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2239](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2239) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For an arbitrary finite-range invertible hopping block with a strict singular-value margin and uniform drain loss, the signed integrated crossing count at any one cut equals a Fredholm index. Among bounded linear counters supported on crossings, only multiples of this signed count are locally constant throughout the class.

The protocol sums independently launched input modes. The limit takes remote boundaries away before long observation times. The converse already follows by finite permutations in a flat trivial phase. The line gap and the stipulated block structure are essential to the result as stated.

## Sources and relation to previous results

No previous solution found for this card. The loss displacement principle, including disordered versions, is prior work. I give a single-cut counting identity and a converse that classifies counter weights.

[Rudner and Levitov](https://arxiv.org/abs/0807.2048), [Rakovszky, Asbóth and Alberti](https://arxiv.org/abs/1611.09670), [index theory of quantum walks](https://arxiv.org/abs/0910.3675) and [Exceptional Topology of Non-Hermitian Systems](https://arxiv.org/abs/1912.10048).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A single-cut loss index and a converse calibration theorem for disordered walks. Whole question for a specified class of dissipative lattices as requested. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
