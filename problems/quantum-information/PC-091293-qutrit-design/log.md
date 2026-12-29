# Verification

The [development record](trace/session.jsonl) retains the block-matrix lemma, the exact test and the proof. The written proof covers all parameter values. In particular it gives the coefficient equations for every nonzero pair, since a generic symbolic nullspace alone could miss specializations.

Run `python3 check.py` with SymPy. The [output](check_output.txt) records the linear algebra check, vector identity, kernel reproduction and verification of the known 21-ray construction. These are independent algebraic checks, with no fitting of candidate designs.
