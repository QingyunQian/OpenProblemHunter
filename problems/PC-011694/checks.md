# Independent checks and limitations

Run `python3 verify.py` with Python 3.10 or later. Exact checks cover 514 isotropic three-qubit spaces, 114,776 collar splits, 24 rational mixtures and 174 qudit Weyl subgroups, including 11 noncyclic ones. Both remote CPU runs agreed. These finite checks supplement the proofs and do not simulate the string-net circuit.

The construction of the exact reference is independent of the exact circuit theorem. The circuit conclusion invokes the latter with its fixed geometry and ancillary registers, without independently proving it. The entropy and fragment errors alone have not been shown to imply either extra hypothesis.
