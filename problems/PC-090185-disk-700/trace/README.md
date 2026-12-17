# Redacted computation trajectory

[The chronological export](timeline.jsonl) covers the search from the force kernel through scoring. Each JSON line gives the UTC last-write time from the original run directory and the event's relative filename. Source snapshots include the search code. Log records include the captured runs, unsuccessful trials and timing observations. Checkpoint events mark writes of intermediate point sets. Multiple workers ran concurrently, so log timestamps refer to the final write in each stream. They are not individual trial timestamps.

The [work log](../log.md) maps this sequence to the commands and the decisive moves. Shell commands are normalized to relative paths. Host details, private paths and unrelated session activity have been omitted. This is an export of the computational part of the Codex run from its artifacts, not a complete chat transcript.

## Recorded search and checks

- First scan, Python flip17.py with worker arguments [0](f17-0.log), [1](f17-1.log), [2](f17-2.log), [3](f17-3.log).
- Second scan, Python flipB.py with worker arguments [0](fb17-0.log), [1](fb17-1.log), [2](fb17-2.log), [3](fb17-3.log).
- [Polish](polish.log), [conversion and integer bounds](exact.txt) and [original checker](../check_output.txt).

An additional run from a fresh archive used the two selected moves and the separate verifier.

~~~text
python3 replay.py
transfer 518 356599.6542128185
transfer 316 356599.6031237964
polish 356599.60300462303

python3 -IS verify.py
N = 700 pairs = 244650
max squared radius = 9999999999999997239200718396049543000745 / 10000000000000000000000000000000000000000
356599.6030046234980877965013 <= E < 356599.6030046234980878209663
PASS   E < 356599.638937
~~~
