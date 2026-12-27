# Independent checks and limitations

Run `python3 verify.py` with NumPy. It compares the angular formula with explicit layers for four regimes, checks seeded competing stacks and evaluates the absorption estimate. The continuous optimization and stability theorem are analytic.

It does not cover transverse patterning or optimize reflection exactly at positive absorption. The perturbative estimate uses integrated loss, which can grow with thickness at fixed absorption per unit length.
