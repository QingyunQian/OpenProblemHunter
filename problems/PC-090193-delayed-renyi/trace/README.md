# Redacted execution excerpts

UTC, 17 December 2026. These are selected research and verification records. Commands are shortened to remove host details, local paths, unrelated tasks and account data. The accompanying [work log](../log.md) gives the development of the argument.

| Time | Tool and operation | Observation |
|---|---|---|
| 08:07–08:10 | GitHub search for PC-90193 and read #1998 | Proposal by QingyunQian. No solution issue found. |
| 08:11–08:13 | Web searches for delayed additivity, repeated uses and min-entropy | Found Yuxuan Zhang's small-order construction and Jinzhao Wang's Hexagon manuscript. Verified the platform of the latter because the same numeric identifier on arXiv refers to another paper. |
| 08:12:20–08:14:21 | Fetch Hexagon PDF, pdftotext, inspect Theorem 1, the order interval and Section B on interpolation | With N equal to two and delay parameter one the theorem covers three copies through order one plus a positive constant. |
| 08:15:13 | Read the official problem and solution indices | PC-90193 open, expert review. |
| 08:18:11 | Python standard library, first host | Output below. |
| 08:18:20 | Python standard library, second host, file comparison | Identical output. |

~~~text
python3 -IS check.py
m = 3 b = 292 two copies = 584 additive at three = 876
witness upper bounds for orders infinity and 4 = 656 2624/3
gap at order 4 >= 4/3
dimension, union bound and gap checks for m = 3 through 64
24 Wick slot permutations, 16 labelings each
raw signed, absolute, Wick, bound = 31816 85768 161320 178848
toy star contraction = 1, one sign reversed = 1/2
PASS
~~~
