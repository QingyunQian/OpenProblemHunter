# Independent checks and limitations

Run `python3 verify.py` with NumPy and `python3 verify_matrix.py` with the standard library in this directory. The first test bounds every signed integer partial sum, enumerates the local strategies, checks a saturating assignment, compares five complete slices with Gray enumeration and evaluates the W moments in intervals. The second reconstructs the tensor by lexicographic minima and uses complex interval Pauli entries for all 4,913 ordered triples. A slower alternative for the local bound is `python3 verify.py --stdlib`. No optimizer is required for verification.

The exact threshold remains open. I do not claim optimality among 16-setting tests. I could not independently access the Zenodo lower-bound report cited by the question. The upper bound here is independent of it.
