# Verification

Run `python3 certificate.py` with SymPy. The [record](trace/session.jsonl) includes a failed first normalization of the boundary integral. Replacing the sum over high coordinates by the derivative of the difference of means gives the missing factor N/(kl). The [final output](check_output.txt) reports the rational identity checks and both independent inhomogeneous benchmarks. The constants enter only the final assertion. The leading polynomial sets a common scale after the nullspace solve.
