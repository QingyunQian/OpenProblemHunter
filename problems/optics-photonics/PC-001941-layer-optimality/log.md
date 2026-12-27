# Work log for PC-1941

Use field phase as the independent variable. Optimize whole half-turns and a free residual arc at a common price for length, then add norm-preserving padding when the price vanishes. A bounded spacer matches maximizing directions and controls the perturbative series for integrated loss.

Run `python3 verify.py` with NumPy. It compares the angular formula with explicit layers for four regimes, checks seeded competing stacks and evaluates the absorption estimate. The continuous optimization and stability theorem are analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
