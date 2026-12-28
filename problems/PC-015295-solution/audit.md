# Points to check in the equivalence

1. A projection of a relation need not be the support of a sum of weights. The fusion relation in the first necessity argument is obtained by projecting a preserved relation. Summing out auxiliary labels is used later only after proving uniqueness of their values.
2. The argument that the group is abelian uses the two outer copies of the group in the domain of the same homomorphism. A separate choice of a Mal'tsev operation for each generated relation would not suffice.
3. Proportionality of rows is over the complex numbers. Invariance of magnitudes alone would give no third-difference condition on phases. The swap argument applies to the product with one shared last variable and disjoint copies of all internal variables.
4. A graph weight can vary in the input pair. Dividing two consequences of row equivalence avoids demanding a new inverse-weight constraint. Auxiliary indices have disjoint sorts as in the original definitions.
5. The radical calculation uses the pairing restricted to the summation subgroup. The ambient pairing need not be perfect. The zero partial sum is explicitly allowed.
6. The cost estimate counts independent coordinates, including coincident shifts. As a test case, on $`\mathbb Z/2`$ the table $`(-1)^{abc}`$ fails (1) with the first and second coordinate shifts since its second difference is $`(-1)^c`$. The unary table with values $`1,i`$ passes, even though the second difference at the two unit shifts is $`-1`$. Thus the test does not impose bilinearity or assume odd order.
7. The input here is already a fusion category in specified bases. Recognizing whether a purported set of data defines such a category, minimizing over gauges and evaluating invariants with the category as part of each instance are outside the question.

## Finite tests for the improved comparison bound

Run `python3 -B quadratic.py`. The function `obstruction(add, r, f)` takes the already verified addition table indexed from zero, with identity zero, an arity and a total nonzero scalar table on tuples with exact multiplication and equality. It returns a violating triple or `None`. This routine addresses the table step. The caller supplies the group and the entries from the diagrams.

The test loop enumerates all tables with values among the indicated roots of unity for seven small cases, including noncyclic groups, even order and repeated directions. A separate all-shift reference uses differences of modular exponents. It checks each returned witness by that second representation. Three rational tests include a nonconstant magnitude, a common factor and a scalar. The full output is in [check.txt](check.txt). These examples test the algorithm, while the proof of the criterion and the bit complexity do not depend on them.

The proof now makes the joint purification step explicit. Equal complex magnitudes alone would be insufficient to justify it. Ratios of entries are roots of unity, so every free exponent cancels within each table, even when its overall scalar has infinite multiplicative order.

## Uniform algorithms

Run `python3 -B uniform.py` with `quadratic.py` beside it. The group table and exact scalar tables, or linear constraints and a normalized phase oracle, are its inputs. These further tests cover the following points.

1. The chain tests are compared with the generator tests on the same 97,767 tables as the all-shift comparison. Every returned witness is checked in the additive phase representation and the strict bound on the number of comparisons is asserted per table. There are 3,309 positive cases.
2. The 224 support-and-phase tests use seven groups including the trivial group, mixed prime orders and noncyclic groups. They use an independent direct enumeration in cyclic coordinates. Repeated equations, negative coefficients and uneven cyclic orders are included.
3. The next 56 checks target off-diagonal blocks with a nontrivial common divisor and residual linear characters. The test on 48 independent binary variables gives equal populations at exponents zero and two modulo four. The sum cancels completely despite the large support.

The uniform result uses a factored common scalar. It does not assert a polynomial-size representation of every compositum of input fields.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
