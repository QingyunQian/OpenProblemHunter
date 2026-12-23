# PC-90177 · At least 6538 violated contexts

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Partial result.** For the five-qubit elliptic Pauli quadric in [PC-90177](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90177), the contextuality degree satisfies

$$
 6538\le d_*\le7087.
$$

The [proposal by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/1978) gave the interval 6528 to 7087. The new lower estimate reduces the classical correlator ceiling by 20 to 6559. No improved assignment is claimed.

The [proof](proof.md) counts nonzero paired principal minors in suitable Pauli frames. With the paired rank fixed, this bounds the product of the absolute nonzero paired eigenvalues from below. Applying the same argument to a quadratic polynomial of the shifted matrix eliminates the last four candidates. The calculation uses [the proposers' pinned coefficient sieves](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/c90f58e8ad433be69dff64cd450fb5d41aea62a6/elliptic) as its input, with the enumeration extended through 6537. The new argument assumes no assignment symmetry.

## Quick checks

From this directory run the following with Python 3.12.3 and its standard library.

~~~sh
python3 -IS geometry.py
python3 -B check.py
~~~

[Geometry output](geometry.txt) · [Product tests](checked.txt) · [Work log](log.md) · [Research files](trace).

The second check compares the two stored enumerations, including prefix counts and every surviving polynomial. It recomputes the integer moment and rank restrictions, the minor bounds and the transformation on all 47 candidates. The files store the count of violations, counts of retained prefixes by degree, number of full candidates after the original rank test, then each descending coefficient tuple with trailing zeros removed. Fields are separated by vertical bars. The Sturm wrapper omits final empty levels, which are padded with zeros when comparing.

## Full replay

To regenerate the exhaustive input lists, use NumPy 2.5.5 and python-flint 0.9.0 with the two original Python files from the pinned proposal. Obtain them in a fresh directory and verify their identities. These commands can run for several minutes. Adjust the final argument of replay.py for the desired CPU worker count.

~~~sh
mkdir original
base=https://raw.githubusercontent.com/DelicateNorman/pc-open-questions-20261216/c90f58e8ad433be69dff64cd450fb5d41aea62a6/elliptic
curl -fsSL "$base/sieve.py" -o original/sieve.py
curl -fsSL "$base/sturm.py" -o original/sturm.py
sha256sum -c sources.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B replay.py original sieve 6501 6537 4 > fresh-sieve.log
python3 -B replay.py original sturm 6501 6537 4 > fresh-sturm.log
python3 -B check.py fresh-sieve.log fresh-sturm.log
python3 -B check.py fresh-sieve.log trace/sturm.log
~~~

The first traversal calls the original sieve. The second uses the other implementation's child generator and power-sum routine to recover the full tuples. With multiple workers line order varies. Both paths use the same underlying necessary arithmetic tests and different exact polynomial checks. The proof needs expert review and has no official checker.

The context and earlier upper bound are in [Li, Gupta and Ganesh, §13](https://arxiv.org/pdf/2610.26465v2) and the proposal linked above. OpenAI Codex assisted with research, proof development, code, verification and writing. Original text and data here are licensed under CC BY 4.0 and original code under Apache-2.0. External work remains subject to its own terms.
