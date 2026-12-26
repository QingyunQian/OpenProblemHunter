# Work log for PC-4501

27 December 2026, UTC+8. Times are approximate.

A floating comparison suggested a gap, but taking entrywise absolute values before propagation destroyed it. Switched to weighted column powers. Rounding broke orbit symmetry in trial weights, so the final certificate takes the minimum on each orbit and verifies the Haar lower bound again.

See the [research record](trace/README.md) and [checks](trace/check.txt).
