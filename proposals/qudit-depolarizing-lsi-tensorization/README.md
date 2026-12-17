# Non-tracial depolarizing 2-LSI tensorization in dimension at least three

Run python3 verify.py with NumPy and SciPy. Single-site tests include known tracial examples. Fang (arXiv:2610.00187, Appendix A) settles all tracial tensor powers. The two-site tests use non-tracial spectra (0.15,0.35,0.50) and (0.1,0.2,0.3,0.4). They check equality on product extremizers, invariance under a complex change of basis for a classically correlated input, and the Dong et al. bound on random positive operators and entangled perturbations. Invalid inputs and the tracial case are rejected by the witness screen.

The numerical tolerances exclude very nearly tracial or scalar cases. A candidate violation needs an independent rigorous error bound. The printed output is in verification_output.txt.
