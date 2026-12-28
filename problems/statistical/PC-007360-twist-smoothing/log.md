# Research log for PC-7360

## Reproduction log

2026-12-28 10:18–10:20 UTC. Reviewed the finite-box question, signed trit theorem and zero-current patching and entropy principles. Direct PDF retrieval of the dimer preprint failed, so the accessible 2023 preprint text was used for theorem numbering. Choosing trits greedily can disclose their orientations. The entropy argument uses a preassigned grid and padding to preserve its phase.

2026-12-28 10:20:50–10:20:51 UTC. The remote single-thread CPU check, python3 verify.py, returned

~~~
229 tilings, twist counts [(-1, 1), (0, 227), (1, 1)]
omitted (0, 1, 0) (1, 0, 1) exteriors 1 signed change 1
omitted (1, 0, 0) (0, 1, 1) exteriors 1 signed change -1
~~~

This independently checks the example used for periodic insertion by exhaustive small-box enumeration. The general sign assertion uses the trit theorem and the entropy constants are existential.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Tightness and Gaussianity of the residual summand have not been proved.
