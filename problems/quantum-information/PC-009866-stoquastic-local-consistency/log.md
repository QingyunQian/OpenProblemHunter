# Work log for PC-9866

The parity implementation exposes only one share of each working wire per physical gate. Initial logical zeros are loaded by swapping two parked shares separately. On the converse side I used the averaged one-copy state so a malicious proof need not factor across copies.

Run `python3 verify.py`. Exact checks cover 64 parity-wire inputs, four nine-gate histories and 1,022 frequency-square tests. The promise separation and list equivalence are analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
