# Research log for PC-15767

## Reproduction record

2026-12-28 08:02 UTC. Read PC-015767 and checked the published hypergraph question, the sparse packing optimum and Wein's interpolation propositions. Treating the distance graph as an independent-edge random graph fails because a single original edge can create many conflicts. Counted distinct endpoint pairs and overlapping simple witness paths instead. For greedy, an independence assumption between competing child branches would also fail. The empty-ball event uses only agreement through the first relevant acceptance.

2026-12-28 08:03:51 UTC. The first SSH host timed out. On an alternate remote CPU, single-thread Python 3 ran the script with the following output.

~~~
shared path pairs [54, 2556, 74628]
branch prefixes 12960
entropy margins ok
~~~

Run python3 verify.py with the standard library. The checks enumerate small path overlaps, compare full and branch-only priority prefixes on a test tree and check rational entropy margins. These are finite diagnostics. The asymptotic arguments are in proof.md.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The local algorithm question has matching bounds in the stated regime. Growing d and general polynomial-time algorithms remain open.
