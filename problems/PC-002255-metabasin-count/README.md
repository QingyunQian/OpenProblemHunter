# Enumeration of potential-energy metabasins to define configurational entropy in glass-formers

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2255](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2255) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I specify a grouping by conditional survival and mixing of the actual quench trajectories. Simultaneous bounds certify selected groups. Independent equilibrium pairs estimate their order-two effective multiplicity, with a completion interval controlling the contribution of all unresolved minima.

An operational construction for an equilibrated liquid. Mesh, branch and kinetic tolerances are inputs. The estimate can be inconclusive. The regression uses a finite reference process, with no claim of measured entropy for a particular glass.

## Sources and relation to previous results

No prior solution found for this card. I combine kinetic certification without a Markov approximation on minima with an independent, unequal-weight equilibrium count and a residual bound.

[Configurational entropy perspective](https://arxiv.org/abs/1902.07679), [Doliwa and Heuer](https://arxiv.org/abs/cond-mat/0205283). Uses standard Rényi collision entropy and Hoeffding bounds.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A killed-trajectory exchange test and collision entropy with a residual-mass bracket. Construction of the time-dependent grouping and finite-sampling equilibrium estimator requested on the card. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
