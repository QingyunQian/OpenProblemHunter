# Shared numerical checks for PC-9587 and PC-9591

The [script](check.py) was run on a remote CPU with Python 3 and mpmath 1.3.0. The license line and description were added for archiving. See the [recorded output](remote-check.txt).

At three principal frequencies and two positive argument pairs we test the resolvent jump, the lower-bank continuation and the split of the BD product into mixed and equal-index pieces. The last identity also tests the equal-index normalization used in PC-9587. In units H=1 we independently integrate the composite spectral density on the antipodal section at R=0 and 0.62, truncating the frequency at 32. These are pointwise consistency checks. They do not verify the tensor constraints or the analytic continuation on a full domain. See the two proofs for the arguments beyond these tests.

Text CC BY 4.0. Code Apache-2.0.
