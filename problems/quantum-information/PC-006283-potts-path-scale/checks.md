# Independent checks and limitations

Run `python3 verify.py` with NumPy. Examples at q=3,4,5 compare full block singular norms, sampling means and direct contractions. The trace argument and bit-complexity bounds in the proof cover arbitrary sizes.

The algorithm takes time polynomial in q to the block width, the input length, the inverse accuracy and the log inverse failure probability. The superlogarithmic portion of the polylogarithmic grouping regime and the general complex-parameter dichotomy remain open. This is not a relative approximation.
