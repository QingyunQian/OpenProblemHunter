# Work log for PC-13111

A naive edge test loses one power of the surviving-wire probability. Treating the middle gates as vertices uses two surviving wires for a final edge. The input-edge estimate was optimized using several ratios of Schmidt amplitudes, then enclosed by rational upper sums.

Run `python3 verify.py` using the standard library. The remote run returned a first-edge bound of 72652181599571153/343597383680000000 and a last-edge probability of 294/625. The resulting bound on a+b+3ab is 210504468472473727571/214748364800000000000, strictly below one. The program verifies the integral bound, not an implementation of the sampler.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
