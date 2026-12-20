# Exact adaptive T-count at five qubits

Qingyun Qian and Huai-Ming Yu

For the model in [PC-90482](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90482) we obtain

$$T^*(5)=10,\qquad 11\le T^*(6)\le14.$$

We exclude even postselected stabilizer preparation of the five-qubit phase state from nine perfect T states, and of the six-qubit phase state from ten. The proof has a finite exhaustive component. We do not determine the asymptotic slope.

## 1. From a gate to a Pauli projection

Write $|T\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2$ and $|\psi_N\rangle=C^{N-1}Z|+\rangle^{\otimes N}$. Inject one T resource per T gate (use a Clifford S correction for the other sign). Concretely, CNOT the data into the resource and measure the resource in Z. The two branches act as T and, up to phase, its inverse, which S corrects. Thus if the worst-case count is at most $n$, supply all $n$ states at the start, run on plus inputs, choose a nonzero branch and finish by measuring every surplus register in the computational basis with a possible outcome. Exactness leaves $\psi_N$ times a stabilizer factor. This remains true with unused resources, since those too can be measured. The reduction is in the spirit of [Beverland et al.](https://arxiv.org/abs/1904.01124) and [Balada Gaggioli and Mareček](https://arxiv.org/abs/2610.31115).

For completeness, store the running state as a Clifford applied to a projection of the $n$ T inputs tensored with fixed stabilizer ancillas. Keep an independent commuting signed Pauli group of constraints, including the ancilla Z generators. Pull each next measurement through the Clifford. If its desired signed Pauli $Q$ anticommutes with a stored generator $G$, applying $(I+QG)/\sqrt2$ has the normalized effect of that branch since $G$ fixes the state. It is a Clifford, absorbed on the outside. Otherwise multiply away ancilla Z factors. The pulled-back projection is redundant or supplies another commuting constraint on the inputs. Impossible signs are ignored. This induction does not require a fixed measurement order across branches.

The final state has exactly $n-N$ independent Pauli stabilizers on the input side after discounting the ancillas. Indeed $\psi_N$ has none except the identity by the spectrum below. Pull back the full final stabilizer and complete the stored subgroup with any missing generators, which are already deterministic on the projected state. After stripping ancillary factors this is a rank $k=n-N$ signed isotropic projection on the $n$ resource qubits. A surviving projection must be Clifford equivalent, with stabilizer factors, to the target. Hence every Pauli expectation must have a value present for the target with such factors. In particular a Pauli acting only on the input side also obeys this test.

## 2. Required spectrum

A nonzero bit shift $x$ in the computational basis changes the target phase at exactly two strings, the marked string and its translate. The expectation of $X^x Z^z$ is the Walsh sum of this derivative. At $z=0$ it is $1-4/2^N$. At $z\ne0$ the constant part drops out and the two exceptions either cancel or add, giving magnitude zero or $4/2^N$. With zero shift only the identity has a nonzero expectation. In Hermitian conventions the necessary set is

$$0,\quad \pm 1,\quad \pm 1/R,\quad \pm (R-1)/R,\qquad R=2^{N-2}.$$

A term of magnitude $1/R$ occurs, by using a nonzero $z$ orthogonal to a nonzero $x$. Clifford maps preserve these tests as do pure stabilizer factors (their expectations are zero or unit). If a resource qubit is untouched by every generator, its X expectation is $1/\sqrt2$. Hence every input column must be touched.

## 3. Enumeration and coverage proof

Work first modulo Pauli signs. At site $i$ write the two columns $a_i,b_i\in\mathbb F_2^k$ of generator coefficients in the local **X,Y** basis. Coefficients 00, 10, 01 and 11 give I, X, Y and Z. Exclude 00 as an entire column pair, as just proved. The rows are independent iff the combined columns span $\mathbb F_2^k$. The commutation condition is

$$\sum_i a_i\wedge b_i=0,$$

because the two local basis Paulis anticommute. Enumerate all multisets of unordered column pairs up to the common action of $\mathrm{GL}(k,2)$. Site permutations preserve the input, and the Clifford $(X+Y)/\sqrt2$ swaps X and Y, negates Z, and fixes the T ray. Generator signs are all tried, absorbing any sign changes. A common linear change of columns is just a choice of generators.

[magic.cpp](magic.cpp) stores the lexicographically least sorted label list per orbit. A prefix of a least sorted list must also be least, since appending a common remainder after applying an improving map cannot remove a strict prefix improvement (the sorted combined list has its first entries no larger than those of the improved sublist). At length three or above, use a table of all triples and maps to their least images. For a candidate list with initial triple $J$, a triple admitting a smaller image rules it out. If none does, a competing full-list image at most the candidate must take some triple to $J$. Thus only the stored maps for triples with minimum $J$ need be examined. Identical triples are visited once. The inverse image of the first three **labels with multiplicities** is unique for a given invertible map, so the equality count gives the stabilizer order $a$. At the last site the wedge sum fixes the needed wedge, and the span is checked. Prefix pruning never uses the signs.

As an independent count, weight each representative by

$$
\frac{|\mathrm{GL}(k,2)|}{a}
\frac{n!}{\prod_p m_p!}\,2^{\#\{i:a_i\ne b_i\}},
$$

where $m_p$ counts equal unordered pairs. This recovers all ordered independent isotropic generator lists touching every column. On $i$ sites, after $j$ independent commuting rows the next row has $2^{2i-j}-2^j$ choices in the orthogonal space outside their span. By inclusion-exclusion the required sum is

$$
\sum_{i=k}^n(-1)^{n-i}\binom ni\prod_{j=0}^{k-1}(2^{2i-j}-2^j).
$$

[verify.py](verify.py) checks the sum with arbitrary-precision integers. The C++ accumulator has 128 bits.

## 4. Checking a representative

For generator products $G_u$ indexed by $u\in\mathbb F_2^k$ and a sign string $s$, put

$$
D_s=32\sum_u(-1)^{s\cdot u}\langle G_u\rangle_T,\qquad
B_s(Q)=32\sum_u(-1)^{s\cdot u}\langle QG_u\rangle_T .
$$

The expectation is in the product input. A zero denominator is an impossible branch. For any Hermitian Pauli $Q$ commuting with the rows the output expectation is $B_s(Q)/D_s$ by idempotence. Anticommuting Paulis have zero expectation. Since the input single-site expectations are $1,1/\sqrt2,1/\sqrt2,0$, scaling by 32 puts all these sums in $\mathbb Z[\sqrt2]$ through ten sites. Products are signed, including phases from multiplication. We compare coefficient pairs exactly.

The first implementation uses binary X,Z masks and the phase rule for $i^pX^xZ^z$, with extra exponent $2z\cdot x'$ on multiplication. A transverse word also contributes the phase $i^{-\operatorname{wt}(z)}$ after conversion to Hermitian letters. The code evaluates all signs by a Walsh transform. It first requires both denominator coefficients divisible by $R$, since a value of magnitude $1/R$ must occur. This follows also when there are ancillary factors, by taking the corresponding pulled-back nonzero expectation and deleting the stabilizer factors.

[alternate.h](alternate.h) uses a different label ordering in the search, directly multiplies I, X, Y and Z with a local phase table, and sums signs individually without the divisibility filter. The orbit machinery is shared. Both calculations try inexpensive tests first and scan all remaining commuting Paulis if necessary. A necessary-spectrum rejection needs just one offending Pauli per sign. The reported survivors would require further checking if present.

| $n$ | $k$ | $N$ | Classes | Ordered lists | Surviving classes |
|---:|---:|---:|---:|---:|---:|
| 6 | 2 | 4 | 293 | 5,693,490 | 1 |
| 9 | 4 | 5 | 43,138,019 | 71,212,305,224,780,697,600 | 0 |
| 10 | 4 | 6 | 606,277,405 | 18,163,124,249,065,307,769,600 | 0 |

The first row is a positive control using the known achievable resource count. The two zero rows exclude the assumed branches. These are exhaustive program results, with source and [recorded output](check_output.txt) for reproduction.

## 5. Upper bounds

Use the [Gidney–Jones six-T CCCZ](https://arxiv.org/abs/2106.11513) and a [four-T temporary AND](https://arxiv.org/abs/1709.06648) of the first two inputs into clean workspace. Apply CCCZ to the AND and the last three inputs. Erase the AND by X measurement and a conditional CZ on its two inputs, which cancels the phase of the negative outcome, and reset the measured wire. This gives exactly the five-variable phase on every branch with cost ten. A further temporary AND gives fourteen at six qubits. All work registers may be cleaned and the construction uses no postselection.
