# Verification notes

* A partial snake row has at most one open vertical edge per column and one horizontal edge. The energy accumulator and density make 23 matrices for L=6 at worst.
* A two-qubit gate on a matrix of side 2D uses a bounded amount of arithmetic per entry. No D by D dense gate is formed.
* For N=36 and B=60 the star bound gives the variance prefactor 9/(1+36/60)²−1 = 2.515625. Raising q by two multiplies the unpadded matrix budget by sixteen.
* The grouped shot argument uses a finite gap only after fixing L. The proof does not exchange size and accuracy limits.
