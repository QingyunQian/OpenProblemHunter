# PC-14814 · Distributed symmetric extendibility of Werner states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14814) · [Proof](proof.md) · [Log](log.md) · [Research record](trace/README.md)

We prove bounds on $-f_*$ without restricting the size of the individual shares. They give the sharp first-order coefficient in the dilute regime. For the reference example in [Open Problem S6](https://arxiv.org/pdf/2612.02372#page=39) with $d=q=8$ and $f=-1/181$, the construction succeeds up to $p=10106$ and the converse excludes all $p\ge10129$. The 22 values between these cutoffs remain open. The bounds in the main theorem apply beyond this example.

## Reproduction

The proof is analytic. The two scripts test different parts of it. Python 3.9 or newer is sufficient for the standard-library script.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B matrix_check.py
```

- [verify.py](verify.py) uses integer and rational arithmetic. It expands the determinant, groups the uniform excitation in a queried subset and sums every remaining environment label explicitly. It checks every subset in its indicated small cases, counts neighbors for the disjointness identity, checks the inequalities on a parameter grid, and certifies the reference table using fractions. See [output](trace/verification.txt).
- [matrix_check.py](matrix_check.py) uses NumPy. It builds determinant tensors from permutation determinants, traces out all plain registers, applies the loss channel by Kraus matrices, and checks the two completeness relations for traceless generators and the three-party swap estimate. It diagonalizes small ordinary star swaps as a check on the cited ordinary bound. See [output](trace/matrix.txt).

These tests do not replace the argument for arbitrary $p,q,d$ or arbitrarily large finite share dimension. Read Sections 3–4 for why a decoder dilation can be used on the entire enlarged space. The endpoint gap in Section 5 uses the actual padded extension instead of the extremal eigenvector used in Section 4.
