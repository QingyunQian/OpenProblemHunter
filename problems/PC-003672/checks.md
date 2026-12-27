# Independent checks and limitations

Run `python3 verify.py` with the standard library. Breadth-first search tracks vertex and two edge parities and does not assume the integer formula for the distance. The second test lifts the error and XORs each occupied bit's incidences directly into the two merged row blocks. Two machines independently gave

```text
r 7 L 3001 n 54018 sector distances 55 62 data 26 aux 28 merged upper 54 syndrome 0, survivor parity 1
r 8 L 5003 n 90054 sector distances 71 79 data 30 aux 32 merged upper 62 syndrome 0, survivor parity 1
r 10 L 10007 n 180126 sector distances 109 119 data 38 aux 40 merged upper 78 syndrome 0, survivor parity 1
r 12 L 22001 n 396018 sector distances 155 167 data 46 aux 48 merged upper 94 syndrome 0, survivor parity 1
```

The last two tests also probe lengths below the convenient sufficient analytic cutoff. Their distances here are computed by BFS. The infinite-family proof uses the stated cutoff. The first example satisfies 49 × 61 < 3001. The surviving witness would give zero parity if the two data copies were mistakenly counted on a single cluster.

The upper bounds on merged distance need not be tight. The conditional weak-expansion theorem and the published finite instances remain intact. A requirement of connected seed support would change the problem.
