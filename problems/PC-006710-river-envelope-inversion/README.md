# Separating past uplift and rainfall from river topography

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-6710](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6710) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive the time-reparametrization ambiguity for all positive exponents, an exact envelope and contact test for lost uplift information including shocks, and a count of independent dates and cumulative uplift measurements at finite resolution.

Detachment-limited monotone tree with specified drainage area and base-level conventions. The closed-form envelope is for uniform uplift. A prescribed spatial pattern uses path integrals.

## Sources and relation to previous results

No earlier solution found. I use the standard forward characteristic method to describe the full inverse contact class and separate calendar ambiguity from information lost at shocks.

[Stream-power characteristics](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/jgrf.20031), [linear inversion](https://agupubs.onlinelibrary.wiley.com/doi/10.1002/2014JF003079). Uses Hopf–Lax evolution.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An erosional clock and a contact-envelope inversion for nonlinear stream power. Nonlinear profile equivalence, tributaries and minimal dating data for exposed and hidden ages. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
