# Reproduction and scope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [proof guide](README.md) identifies the main theorem, its assumptions and the independent special cases. See [selected dated records](trace/README.md) for the work history.

## Reproducing the finite checks

Use Python 3.10 or newer with assertions enabled. No external packages or downloaded input data are required. From the directory containing this file, run

~~~sh
python3 -IB -Werror replay.py
~~~

The [driver](replay.py) uses a separate process per test. It compares each standard output byte for byte with the indicated text record. The archived tests were run with Python 3.12.3 on remote CPUs.

| Script | Output | What was checked |
|---|---|---|
| [Four-point test](special/check_lines.py) | [Saved output](special/lines.txt) | Four-point exponents, independent lifts, all binary functions and all binary subspaces of the small affine plane |
| [Pairings](special/check_pairing.py) | [Saved output](special/pairing.txt) | Evaluation product ranks over the field of 16 elements, finite traces and one-axis chain complexes with a failing control |
| [Multilinear test](multi/check_multilinear.py) | [Saved output](multi/multilinear.txt) | Branching hulls on the Petersen graph, failure of joint independence, center complexes and augmentation kernels on a torus |
| [Scalar phases](check_phases.py) | [Saved output](phases.txt) | 255 monomials, cyclic carries through four slots, the uniform shift bound and all 32,768 binary masks on the nonzero elements of a 16-element field |
| [Value counts](check_values.py) | [Saved output](values.txt) | All 105 odd parameter residues modulo 210, 40 examples of shifted digit sets and 16,400 falling-factorial tests over finite unramified rings |

The [first two tests](special/trace/README.md) and [multilinear check](multi/trace/README.md) have separate notes on their examples and proof dependencies. The small examples deliberately use much smaller parameters than the arithmetic construction. In particular the scalar masks use a toy set of allowed frequencies consisting of powers of two. Exactly 16 masks satisfy that restriction modulo two, and only zero does modulo four. This checks the need for the higher digit in the Fourier argument. The test does not impose the full tower hypotheses on the toy field.

## Analytical inputs

The code and tower data are those in [Li et al.](https://arxiv.org/abs/2612.39619), in particular Sections 4.1, 4.2 and 5.3. The direct spectral theorem uses the growing distance in that paper and the explicit local structures verified in [the multilinear note](multi/README.md). It does not use the Pontryagin evaluation formula or a choice of logical representatives for the addressable bits. The [separate four-point argument](special/README.md) does use the cohomology operations from Sections 4 and 5.

The tests do not construct the tower, verify its distance or check the asymptotic theorem formally. The homological and polynomial arguments rely on the written proofs. No independent external validation is claimed.
