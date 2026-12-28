# Research log for PC-5434

## Verification log

2026-12-28 10:32–10:36 UTC. Read the step-potential definition, figure 16 and discussion. A naive harmonic partition determinant vanishes because the reciprocal alias count can be less than three on positive volume. The proof bounds the higher terms uniformly on quartic-scale displacement neighborhoods instead.

2026-12-28 10:36:16–10:36:22 UTC. Single-thread remote CPU execution of python3 verify.py gave the integer enclosure numerators and common denominator below. The last two floating-point columns of the original rows are omitted.

~~~
FCC 58 96 [168399443024, 190771965198] 884736000000
BCC 58 96 [122265377056, 144589061268] 884736000000
SC 58 96 [134924570880, 159073111040] 884736000000
endpoint deficit comparison 4.695717505634861e-05 7.4088e-05
~~~

The proof compares the exact fractions. The endpoint comparison is separately checked with rational square and cube bounds. Neither calculation extrapolates finite-size fits to thermodynamic pure phases.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

Each displacement is restricted to a fixed multiple of T^(1/4). The unrestricted Gibbs ensemble and global phase boundaries remain open.
