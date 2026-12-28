# Finite reproducibility checks

These checks accompany the [width note](proof.md) and the
[influence analysis](cones.md). They cover the classwise packing
and transport arguments and a family of reversible linear maps.
They do not reuse the [verification suite for Shi's cyclic construction](https://github.com/shiy1022/pc6852-cyclic/tree/dc4bc830f957c53cb2734b416ed34076501f7981)
or test its logical synthesis or decoder.


The accompanying [standard-library script](verify_width.py) can be
run with Python 3.10 or later. Its [recorded output](verified.txt)
comes from a single remote CPU core.

    python3 verify_width.py

It verifies the binary-tree inverse and both exact cone maxima for
heights zero through ten. For each of the two seed codes it enumerates
every representative of each nonidentity logical Pauli. It certifies
the fractional optimum by matching the load of an explicit packing
to $n/w(P)$, including $15/7$ for the 15-qubit $X,Y$ classes and $5$
for $Z$.

An independent small transport test uses the $[[4,2,2]]$ code with
checks $XXXX$ and $ZZZZ$. For every physical nontrivial logical Pauli
$P$ up to phase it tests the code-preserving rotation
$\exp(-i\pi P/8)$. Commuting Paulis are fixed. Each anticommuting
Pauli $R$ has two nonzero conjugation terms with labels $R$ and
$PR$. This permits exact support tests with binary masks alone.
The run covers 60 rotations, 1,380 nonzero transfer coefficients
between nonidentity classes and 5,520 checks of individual
representative supports. Of those coefficients, 288 connect classes
of unequal fractional disjointness. These finite checks supplement
the general proofs.
