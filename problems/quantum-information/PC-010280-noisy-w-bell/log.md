# Work log for PC-10280

Use a pole and three rings as in the pentakis design. Alternate separation of a linear program on the orbits with numerical improvement of their heights. Freeze the rational heights and round the coefficients to integers. Replace all heuristic response searches with the exact local maximization, retaining the fixed identity sign at each site. Derive the quantum moments, bound the radicals by integer square roots and compare by cross multiplication. Independently contract all matrix elements on the one-excitation subspace.

Run `python3 verify.py` with NumPy and `python3 verify_matrix.py` with the standard library in this directory. The first test bounds every signed integer partial sum, enumerates the local strategies, checks a saturating assignment, compares five complete slices with Gray enumeration and evaluates the W moments in intervals. The second reconstructs the tensor by lexicographic minima and uses complex interval Pauli entries for all 4,913 ordered triples. A slower alternative for the local bound is `python3 verify.py --stdlib`. No optimizer is required for verification.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
