# Independent exact boundary check

[The C++ audit](crosscheck.cpp) reads the same four trees and uses integer arithmetic through GMP. Run it from the certificate directory with the GMP C++ development library installed.

```bash
g++ -O3 -std=c++17 crosscheck.cpp -lgmpxx -lgmp -o crosscheck
./crosscheck < faces.txt
```

## Matrix and threshold

The code bisects integer intervals with common denominator $Q=40\cdot2^{16}$. A face center has coordinates $p_j/Q$ and the three varying coordinates have half-width $h/Q$. At each leaf put $L=\operatorname{lcm}_j(Q^2+p_j^2)$. We evaluate each phase directly as

$$
u(p_j/Q)=\frac{Q^2-p_j^2+2iQp_j}{Q^2+p_j^2}.
$$

We construct the unnormalized Sylvester matrix $S=\sqrt{8}H$ by doubling from $[1]$. Let $B=LcDKS$. It has Gaussian-integer entries. For $d$ the smallest integer strictly greater than $2\sqrt{8}|c|L(1/9+2h/Q)$, the integer calculation forms $T=B+B^*-dI$. Both inequalities defining $d$ are checked by squaring. This check rounds the threshold **after** multiplication by $L$ and uses the direct matrix, without the diagonal congruence in the primary verifier. Five positive eigenvalues of $T$ suffice for the strict boundary estimate.

## Counting positive eigenvalues

We use the symmetric $16\times16$ real representation

$$
A=\begin{pmatrix}\Re T&-\Im T\\ \Im T&\Re T\end{pmatrix}.
$$

Each eigenvalue of $T$ appears twice in $A$. Integer matrix powers through $A^4$ and trace products give $\operatorname{tr}(A^k)/2$ for $1\le k\le8$. Newton's identities recover the degree-eight monic characteristic polynomial of $T$ with exact divisions. After omitting zero coefficients, its sign variations count positive roots. Indeed Descartes' rule bounds the positive and negative root counts separately from above. The audit requires the two bounds plus the multiplicity of zero to total eight. All roots are real by Hermitian symmetry, so both bounds are attained.

## Results

The [run](crosscheck.txt) checked all 9,370 leaves. Each had exactly five positive eigenvalues after the shift. The measured volumes sum to one on each face, and the parser exhausted all four trees with no trailing record. Reversing the direction on the first leaf gives only two positive eigenvalues and fails that leaf's test.
