# When Gibbs statistics describe large scales in driven turbulence

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1642](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1642) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A stationary conditional-current identity bounds histogram distance and spectral bias in terms of unmatched transfer and damping. I give a scale-separation criterion, an opposite-work failure case and a circulating Gibbs state.

The quantitative test requires conditional transfer information and regularity. It does not infer a mixing law from the forcing wave number alone.

## Sources and relation to previous results

No prior solution for this card found. The contribution is a common current-residual bound for distributions and unbounded spectral observables together with tests for driven behavior.

[Cascade review](https://arxiv.org/abs/1808.06186), [large-scale dynamics](https://arxiv.org/abs/2609.28173). Uses Gaussian log-Sobolev and Pinsker inequalities.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Conditional transfer and a quantitative Gibbs test beyond zero mean flux. Sufficient regimes and quantitative diagnostics for the stationary large scales and limitations for transfer observables. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
