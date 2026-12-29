# Reflection check

[Original research record](trace/session.jsonl) · [Revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl) · [Exact arithmetic](reflection.py) · [Output](check_output.txt)

Run `python3 -B reflection.py` with SymPy. The input momenta are the central Fourier configuration of the two negative packets. The script retains the energy signs, all three cyclic orderings, the constant subtraction, and the exact simplex monomials. It checks the quartic angular cancellation, then bounds the simplex remainder, the displacement from the central momenta and the entire tail of background insertions. The last interval is displayed as floats for convenience. The comparison to zero is rational.

## Revision 1 (30 December 2026)

Addressed both points of the revision-1 review:
1. Corrected the quadratic angular-average coefficient `B` on line 29 of `reflection.py` from `/4` to `/2` so that the angular average matches `A + B |l|^2 / 2` in `proof.md`. Re-ran `reflection.py` (central rational sum `-30237089122149263/44992639437845299200 = -0.0006720452389533633`, certified enclosure `[-0.000672055181, -0.000672035297]`, strictly inside `(-0.000672056, -0.000672035)`) and cross-checked directly against 4D numerical quadrature of Formula (1).
2. Narrowed the claim from `full solution` to `partial result`, explicitly scoping the convergent quadratures and certified error bounds to weak potentials (`||v||_1 < 1 - |Im K_4|/2`) in the subthreshold strip `|Im K_4| < 2`, while noting that frequencies outside this strip (including above pair threshold) are only outlined via physical-sheet analytic continuation.
