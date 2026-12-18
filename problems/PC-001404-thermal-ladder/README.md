# Memory lifetimes when a mediator transmits thermal errors between anyons

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1404](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1404) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A local toric-code coupling to magnetic lines and independent thermal reservoirs has an exact lifted heat-bath dynamics on ferromagnetic ladders. A mediator fluctuation can reach arbitrary distances along a line. Despite this, syndrome-only recovery has entanglement fidelity tending to one uniformly through one quarter of log L in attempt-rate units.

Both X and Z errors act on horizontal edges. This direction restriction is essential to the argument. The result is in the finite-size Davies limit and does not imply robust self-correction under generic extra couplings.

## Sources and relation to previous results

No prior submission found for this card. The contribution is a specific local interacting mediator and bath with a joint exact stochastic representation and a decoding bound retaining the propagated correlations.

[Quantum memories review](https://doi.org/10.1103/RevModPhys.88.045005), [topological codes](https://www.preskill.caltech.edu/pubs/preskill-2002-memory.pdf). Uses Davies secular dynamics, monotone graphical coupling and Hoeffding bounds.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A thermal spin mediator with transmitted errors and a logarithmic quantum recovery window. The requested determination for a specified local code, mediator and reservoir coupling at fixed low positive temperature. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
