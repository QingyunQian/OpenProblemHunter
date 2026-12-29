# PC-90195 · Two balanced XYZ constructions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Both families have rate $1/41$, all six input dimensions of order $N^{1/3}$ and $D=\Omega_\epsilon(N^{1/2-\epsilon})$ for any fixed $\epsilon>0$. The full target remains open. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) gave the earlier balanced lower bound $4/9-\epsilon$ and introduced the polynomial method used here.

1. The [first construction](proof.md) gives a self-contained proof using socket graphs and a logarithmic auxiliary matrix. Section 7 also treats $\Theta(\sqrt N)$ in a different regime with one fixed input matrix.
2. The [second construction](lifts.md) uses Ramanujan 2-lifts with constant auxiliary dimensions, keeps every classical input distance linear, and gives $D_X,D_Y,D_Z=\Theta_\epsilon(N^{2/3})$ for pure logical operators. Section 5 proves a limitation of the two separate ball estimates used in these proofs. The remaining obstacle to the full goal is an unrestricted lower bound for mixed Pauli operators.

[Work log](log.md) · [Selected dated records](trace/README.md)

## Reproduction

The [standalone verifier](verify.py) and [lift checks](lift_verify.py) use Python 3.10 or later with the standard library. The [original proposal's calibration](https://github.com/QingyunQian/OpenProblemHunter/blob/b155ef641906fff0c9ad5538a25be6323a43f760/proposals/xyz-product-code-distance/verify.py) also requires NumPy. All checks ran on remote CPUs using one low-priority process each. Run the following from this directory in the original Git clone, replacing the SSH alias with your remote CPU host and choosing a remote Python interpreter with NumPy in the second command.

~~~sh
ssh -o BatchMode=yes cpu-host 'nice -n 19 python3 -IBS -' < verify.py
git show b155ef641906fff0c9ad5538a25be6323a43f760:proposals/xyz-product-code-distance/verify.py |
  ssh -o BatchMode=yes cpu-host 'OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 19 python3 -B -'
tar -cf - verify.py lift_verify.py |
  ssh -o BatchMode=yes cpu-host 'set -e; work=$(mktemp -d); cd "$work"; tar -xf -; nice -n 19 python3 -BS lift_verify.py'
~~~

The [first output](checks.txt) and [lift output](lift_checks.txt) are deterministic. The [calibration output](calibration.txt) includes timing. If the old Git object is unavailable, take the calibration script from the pinned link above and stream its contents into the second SSH command.

## Coverage

* The multiplier is checked on all 340 monic polynomials of degrees 2, 4, 6 and 8. Characteristic polynomials are computed independently by bordering the leading principal submatrix and expanding its resolvent at infinity. The verifier checks symmetry, invertibility when the constant term is nonzero, sparsity and both characteristic polynomial identities.
* For all 274 two-row supports with two to four columns and a matching covering both rows, the program finds nonzero edge blocks giving a nonsingular binary check Gram matrix. On 124 supports the original unweighted Gram matrix was singular.
* For all 17,576 ordered triples of binary matrices with one or two rows and one or two columns, direct elimination computes the dimension of the commuting errors for which the two tests vanish. This is compared to the dimension of the generator space. Nonzero spectral separation is checked by a polynomial gcd after removing powers of $x$. Semisimplicity at zero is checked by equality of the ranks of $A_3$ and $A_3^2$. The dimensions agree in all 9,282 cases satisfying both hypotheses of Lemma 1.
* Dropping semisimplicity at zero gives 1,798 failures in 4,732 cases with disjoint nonzero spectra. To test the other hypothesis, take $H_1=H_2=[1]$ and all 168 invertible binary $3\times3$ choices of $H_3$. The two tests fail on 54 choices. The hypotheses suffice, and they need not be necessary for a particular triple.
* For two Hamming check matrices and all 26 small third matrices, the program compares 13,800 single-site Pauli syndromes. A repeated syndrome must correspond to two representatives of the same stabilizer coset, including when the syndrome is zero. This excludes nontrivial logicals of weight one or two in these examples.
* A small product combines a weighted input, a symmetric multiplier with repeated roots, and a Cartesian sum. Direct elimination gives $N=4736$, $K=256$. A weight-18 representative from the construction in Section 6 commutes and lies outside the stabilizer space. The base sizes here are chosen for a small rank test and differ from the asymptotic scaling. The value 18 is an upper bound.
* The pinned calibration passes its exact distance examples, row and column permutation test, Chamon and cyclic dimensions, rectangular rate checks and algebraic small-syndrome examples. Its two perturbations yield 4 and 12 commutator violations.
* The lift verifier gives a weighted base on $K_{4,4}$ and a 2-lift from a Walsh signing. It checks orthogonality of the sign matrix, nonsingular check Gram matrices of orders 16 and 32, and equality of the lifted characteristic polynomial with the square of the original. The unweighted base has singular Gram matrix. The finite example uses a small local all-ones parity check.
* For all 18,472 supports of one to three whole symbols in that lift, the verifier tracks the recovery rounds and independently tests polynomial left invertibility by binary elimination on shifted data rows. It finds 18,184 one-round and 288 two-round recoveries.
* The exact pure-distance check uses a separate spectrally separated triple of size $N=86$, $K=4$. Direct enumeration of the three pure centralizers modulo the full stabilizer space gives classical distances $(2,2,3)$ and pure distances $(6,6,4)$, agreeing with the three product formulas.

These finite checks are diagnostics. The asymptotic statements use the arguments in the proof.
