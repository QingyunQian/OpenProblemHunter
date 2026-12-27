# Work log for PC-8717

I replaced a separate denominator for each call by a common period for the entire parallel layer. On the lower side all single-copy couplings then fit the same cycle. On the upper side a residue decomposition and carry rule attain that period, and input symmetrization distributes wrap errors evenly.

Run `python3 verify.py`. Exact arithmetic checks 60 circulation lifts and 12 digit schemes at 16 target moduli for all four contexts. The argument for arbitrary real laws uses a finite nonnegative flow decomposition.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
