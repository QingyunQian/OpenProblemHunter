# Checks of the analytic counterexample

* The degree is nine with nonzero fixed leading coefficient. The marked points are constant, distinct, finite critical points, the critical values are exactly the two Hermite interpolation parameters, and infinity is the only exceptional point.
* The word choices, the fixed large multiplier $`M`$, and the slice slope are all chosen once. No slope or test function varies with the iterate.
* Properness is checked in ambient coordinates before slicing. Coprime top forms imply that the common zeros at each fixed $`s`$ are finite. The countable exclusion covers every time, including any lower-period coincidences. The shared point with both criticals fixed ensures nonemptiness, but plays no role in the divergent lower bound.
* In the product expansion it is the **divided difference** of the inverse branch that is multiplied. Its leading value is the reciprocal derivative at the corresponding simple root divided by $`M`$. In the negative-over-positive displacement ratio the derivatives therefore appear in positive-over-negative order.
* The exact symmetry at $`s=0`$ centers the logarithm after solving the first relation. Derivative estimates on the error terms are justified by holomorphic bounds on a fixed complex disk, with room around the counting circle.
* A length-$`p_j`$ periodic word gives $`f^{p_j}(u)=u`$ for a critical value. The time from the critical point is $`p_j+1`$, with earlier time one. The period need only divide $`p_j`$ as in the question.
* The final lower bound uses distinct points only. The proper local intersection multiplicities are positive, so retaining the prescribed multiplicities cannot remedy the divergence. No failure of a one-divisor statement is inferred.

## Checks for [prescribed times](schedules.md)

* A marked **point** with preperiod $`m>0`$ needs a word for its **value** of preperiod $`r=m-1`$. The period is $`p=n-m`$. The case $`p=1`$ is permitted even with arbitrarily long $`r`$.
* The initial letter of the common word is fixed to 1. Thus at $`s=0`$ the solution with all marks fixed lies strictly inside the chosen parameter domain. At $`t=0`$ no relation holds for any pair of times.
* The generic slopes are chosen after the word and the leading coefficient. The incidence argument treats every pair $`m<n`$, including pairs unused by the schedules. The same parameter slice works at all times.
* The derivative matrix uses nonzero residues $`q-1`$ modulo $`k`$. The separate choice of leading exponent at $`k=2`$ preserves degree nine. In every case the diagonal weights are between $`L_j`$ and a fixed multiple of it.
* Rouché eliminates the scalar equation, Fourier inversion gives nonsingularity in the other $`k-1`$ coordinates, and division by a simple holomorphic root transfers the result to the actual orbit equations.
* Run `python3 portraits.py` with the standard library. [The script](portraits.py) checks all prefixes beginning with 1 of lengths 1 through 9 and every positive earlier time at each of eight successive allowed iterate times per length. It detects the first repeated window of length $`r+p`$, long enough to compare one whole period past both preperiods. Windows of length $`p`$ alone can repeat prematurely. It also checks the Fourier inverse by integer polynomial division for $`2\le k\le36`$. [Recorded output](portraits.txt) covers 36,864 and 182,204 word extensions in the two cases, including 4,088 eventual fixed points, and 14,910 matrix entries. These tests check the finite identities only.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
