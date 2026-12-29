# Reflection check

[Research record](trace/session.jsonl) · [Exact arithmetic](reflection.py) · [Output](check_output.txt)

Run `python3 reflection.py` with SymPy. The input momenta are the central Fourier configuration of the two negative packets. The script retains the energy signs, all three cyclic orderings, the constant subtraction, and the exact simplex monomials. It checks the quartic angular cancellation, then bounds the simplex remainder, the displacement from the central momenta and the entire tail of background insertions. The last interval is displayed as floats for convenience. The comparison to zero is rational.
