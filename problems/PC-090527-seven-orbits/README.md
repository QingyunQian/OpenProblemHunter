# A pure [[245,223,5]] stabilizer from seven orbits

For [PC-90527](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90527), part 1, we obtain

```math
223\le K(245,5)\le226.
```

The lower bound is the contribution here. The upper bound is from [the proposal, #3707](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707). The prior [Quantavane construction](https://quantavane.com/achievements/quantum-codes/qubit-245-221-5/) has 221 logical qubits and also uses seven blocks of length 35. We save two binary checks. [Our earlier #4704](https://github.com/OpenRSI-Foundation/physics-commons/issues/4704) concerns support constraints at the upper endpoint. These results are compatible. The precise optimum and the separate 252-site question remain open here.

## Certificate

All operations on bits are over the binary field. Let $`a`$ denote the polynomial variable modulo $`a^{12}+a^6+a^4+a+1`$. The twelve-bit vectors $`a^s`$, $`0\le s<4095`$, exhaust the nonzero words, and $`a^{4095}=1`$. This is checked by a shift and XOR recurrence. Write

```math
D(u,v,w)=(a^u,a^{65v},a^{273w}),
```

concatenating three binary coordinate lists in increasing polynomial degree. Use the seven seeds in order

```math
(0,0,0),\ (23,49,1),\ (30,46,14),\ (5,55,13),\
(17,2,7),\ (3,19,3),\ (16,53,6).
```

For each seed $`(u,v,w)`$ and $`j=0,\ldots,34`$ form the three length-36 columns

```math
d_t=D(u+117j+1365t,\ v+9j+21t,\ w+3j+5t),\qquad t=0,1,2 .
```

These are the syndromes of $`X,Z,Y`$ on the site, respectively. In every triple $`d_2=d_0+d_1`$ as the multiplier across $`t`$ is the same nontrivial cube root in all three components. For each bit position, concatenate that bit of $`d_1`$ over the sites, then that bit of $`d_0`$ over the sites. These 36 rows use the symplectic convention $`(x\mid z)`$. Keep a basis. The first checker exports the basis after binary elimination as [rows.txt](rows.txt) with 22 rows, each 490 bits, starting with site zero on the left in each half.

The full binary symplectic Gram matrix on this basis vanishes. Independence gives a stabilizer of dimension 22 in the phase-free space. Choosing commuting Hermitian lifts of its independent generators yields a code of dimension $`2^{245-22}`$. The redundant syndrome representation and a row basis have the same zero sets and collision tests.

## Distance by two methods

[verify.py](verify.py) regenerates the matrix, verifies its rank and isotropy and inserts the identity, every single-site error and every two-site error on distinct sites into one syndrome dictionary. All

```math
1+3\cdot245+9\binom{245}{2}=269746
```

keys are distinct. A nonidentity normalizer element of weight at most four would split into two different errors in this dictionary with equal keys. This proves purity through weight four and distance at least five. For the exact upper witness use zero-based sites and take

```math
X_0 Z_1 Z_5 Y_{11} Z_{57}.
```

It pairs to zero against the rows and raises their rank to 23 when adjoined.

[spectrum.cpp](spectrum.cpp) reads just the binary file, rechecks commutation and enumerates all $`2^{22}`$ subsets of generators in Gray order. The number $`A_j`$ of stabilizers of weight $`j`$ has $`A_0=1`$ and its first positive-weight entry is $`A_{156}=105`$. For $`0\le i\le5`$ compute

```math
B_i=2^{-22}\sum_j A_j [z^i](1+3z)^{245-j}(1-z)^j.
```

Indeed the indicator of the normalizer is the average of $`(-1)^{\langle g,e\rangle}`$ over stabilizers $`g`$ at error $`e`$. The three local nonidentity signs sum to 3 on a zero position of $`g`$ and to $`-1`$ otherwise. Thus these coefficients count normalizer words exactly. The result is

```math
(B_0,\ldots,B_5)=(1,0,0,0,0,422100).
```

In particular every one of those 422100 words is a logical representative. Even before normalization the absolute coefficient sums in the computation are bounded by $`2^{22}3^5\binom{245}{5}=7195807306091593728<2^{63}`$. The same bound covers truncated intermediate products by the triangle inequality.

## How the seeds were found

A first search used a 255-cycle. The constant syndrome pair obstructed odd length and a deletion test on affine subspaces did not give the required commutation. For length 245 we returned to the seven-block idea and used three multipliers of orders 35, 7 and 5. Their binary coordinate dimensions are 12, 6 and 4. The powers of the simultaneous order-three multiplier label the three single-site errors. Grouping nonzero syndromes under the shift and this multiplier allows early rejection of repeated orbits of sums. Starting from the unit seed we sampled compatible prefixes of five seeds, listed individual extensions, and tested pairs of extensions. A multithreaded exploratory search produced an exit-time failure. We switched to a serial search and used its separate result. The certificate and both final checks are independent of the search implementation. The selected [UTC events](trace/events.jsonl) include unsuccessful paths, commands and results, with external text omitted where indicated.

## Replay

From this directory, on a CPU with Python 3.10+ and GCC supporting C++17, run

```sh
python3 -I -B verify.py
g++ -O3 -std=c++17 -Wall -Wextra -Werror spectrum.cpp -o /tmp/pc90527-spectrum
/tmp/pc90527-spectrum
```

The Python check compares the complete basis text with the file. The second computation uses only that file. Both should print `PASS`. No downloads, packages, floating-point tolerances or random seeds are needed.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
