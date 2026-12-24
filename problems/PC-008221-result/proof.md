# Every odd mask of size at least three gives a GYNI facet

Fix a cyclically ordered set of $`N` parties and a set $`M` of marked input positions, with $`|M|\ge3` odd. Use the sum of winning probabilities over inputs of even marked parity. Its upper bound 1 defines a facet of the local polytope. In particular take $`M=\{1,\dots,N-1\}` for **every even** $`N\ge4`.

## A one-dimensional quotient suffices

At a site put $`C_b(x)=b` and $`P_b(x)=x\oplus b`. Their conditional probability tables satisfy


```math
C_0+C_1=P_0+P_1.
```


As in the odd-party argument of [Augusiak et al.](https://arxiv.org/abs/1112.3238), this is an equality of tables, usable with arbitrary fixed responses elsewhere. We work in the linear span of deterministic product tables modulo the span of the saturating ones. Write $`\equiv` for equality there.

A win requires the cyclic equations $`x_{i+1}=f_i(x_i)`. Any constant response forces a unique solution by propagation. For all permutations, with labels $`p_i`, there is no solution if their XOR is 1. Otherwise there are two complementary solutions, exactly one of even marked parity. Hence scores are 0 and 1. Call the zero-score tables bad. All other tables vanish in our quotient. The linear functional “sum of probabilities at one fixed input minus game score” is 1 on bad tables and zero on the others. So it suffices to identify all bad classes. Indeed linear span dimension is affine dimension plus one for each of the two normalized generating sets.

## Delete constants in a bad table

Label a cut by a response site $`i`, immediately before the input $`x_{i+1}` it controls. If constants are present, mark the cuts at those constants. Successive cuts $`i,j` delimit the block of inputs $`(i,j]` in cyclic order. These blocks partition all inputs, with a single cut giving one full turn. In the unique solution, flipping the constant at $`i` toggles exactly that block. At least one block contains an odd number of marks. Choose its initial cut $`i`.

* With at least two cuts, replacing $`C_{x_{i+1}}` by $`P_{x_i\oplus x_{i+1}}` retains the solution. The other permutation gives the same solution as the opposite constant, since the preceding constant fixes $`x_i`. Those two alternatives saturate. By the one-site identity the replacement preserves the class.
* With one cut, the opposite constant saturates and so does the all-permutation completion of even XOR. The remaining completion has odd XOR. It is equivalent to the original table. In detail, if $`q_i=x_i\oplus x_{i+1}` at **all** sites, the resulting permutation labels are $`q\oplus e_i`.

Iteration reduces every bad table to one with all permutations of odd XOR.

## Three cuts connect the permutation tables

Fix any even-XOR vector $`q`. Take the solution $`x` of its equations with **odd** marked parity. Take any three cuts dividing the circle into blocks each with an odd number of marks. At those sites replace the permutations by constants $`C_{x_{i+1}}`. This gives a single bad table.

Any one of the three cuts may be left to the end. For cuts $`i,j,k` in cyclic order, to leave $`k` first delete $`i` and then $`j`. The block starting at $`j` is unchanged by the first deletion. Both replacements restore the original matching permutations. The last cut uses the one-cut rule, where the permutation is the **opposite** one. Cyclically permuting the deletion order proves


```math
P(q\oplus e_i)\equiv P(q\oplus e_j)\equiv P(q\oplus e_k),\qquad P(p)=\bigotimes_i P_{p_i}.
```


Join two cuts when they occur together in such a triple. Group cuts by the most recent marked input up to and including that cut. Cuts in distinct groups have at least one mark on each of the two intervening arcs. One arc has odd count, the other even count at least two. Splitting the latter just after its first mark gives the required third cut. Thus the graph is connected, including cuts adjacent to unmarked inputs.

For any odd vector $`p` and any edge $`ij`, use $`q=p\oplus e_i` to toggle bits $`i,j` without changing the class. Along paths these toggles give every pair flip, hence connect all odd vectors. This proves the quotient has dimension one. In particular the local affine dimension is $`3^N-1` (the four local tables span three dimensions), and the tight face has dimension $`3^N-2`.

## Scope and check

The [original conjecture](https://arxiv.org/abs/1003.3844) and [GYNI overview](https://arxiv.org/abs/1205.3076) concern the specific parity priors. The three-cut argument above handles unmarked gaps without assuming alternating parities of adjacent sites. No statement on the quantum or no-signalling maximum is needed. The accompanying enumeration builds edges from actual scores and the local identity alone. The all-size argument is independent of that check.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
