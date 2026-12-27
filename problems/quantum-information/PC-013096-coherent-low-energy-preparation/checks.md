# Independent checks and limitations

Run `python3 verify.py`. Tests cover 16 diagonal sign gauges, path sums, prefix ratios and a frustrated cycle. The counting lemma and the error analysis provide the asymptotic guarantee. The finite tests do not emulate a search oracle.

The target is an actual state after discarding the auxiliary register. For unrestricted signed inputs the cancellation ratio can destroy polynomial efficiency. General QMA search is not resolved.
