# Verification notes for the disjoint-block reduction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The proof in [blocks.md](blocks.md) is analytic. It applies to arbitrary correctable parts of a fixed partition and may use a different stabilizer code as the output. It constructs a bounded-propagation replacement on the same qubits. The replacement may act across the original partition. Its complete stabilizer bases can include Bell factors with distant endpoints. Its Clifford consequence uses [frame.md](frame.md), which in turn uses [monomial.md](monomial.md) and [transfer.md](transfer.md).

## Review record

All times below are UTC on 2026-12-29.

* Around 12:10 the displacement argument was organized as a simultaneous lift from three separate one-chain fillings. The error phase for exceptional cells was checked before using scalar transfer.
* Around 12:23 the proof was extended to a common stabilizer basis with no geometric condition on that basis. The chosen local Pauli displacement uses a unit-modulus overlap on the current ray. A nonzero Pauli coefficient by itself could contribute to a cancellation.
* From 12:25 to 12:31 the block argument was organized around pairwise operator algebras, control sectors, Bell rays and free factors. The local centralizer of the conditional code was included explicitly, since the original distance need not persist after conditioning.
* From 12:35 to 12:44 the residual group argument was checked for simultaneous input and output bases. A common output basis alone can leave several input bases for different controls. The finite function group and Sylow conjugation in Sections 6 and 7 resolve this. The physical correction uses actual signed stabilizers and the original product to obtain the local permutations. The modified product is used in the correction only after completing the Bell actions.
* At 12:50:08 the independent finite examples below ran to completion. The subsequent reference check distinguished the result for corresponding columns of identical code copies from the reduction for arbitrary partitions.

## Reproduction

Run [check_blocks.py](check_blocks.py) with Python 3.12 using the standard library. The captured standard output is in [blocks.txt](blocks.txt). The run used a remote CPU, Python 3.12.3, at low priority.

~~~sh
nice -n 19 python3 -IB -Werror check_blocks.py
~~~

The first check takes all 216 functions $d:\mathbf F_2^2\to S_3$ with $d(0)=1$. It searches products of translates of differences for the two generating shifts, requiring one common 2-subgroup for every corrected relative value. Of the 216 functions, 194 require a nonidentity correction. The largest shortest length in this generating set is two.

The second check uses a six-qubit state with two duplicated control bits and two further endpoints. Its only two-site stabilizers are the control repetitions. Measuring the four controls leaves all four possible Bell rays on the endpoints. The test verifies the stabilizers, the conditional signs and orthogonality.

The third check uses six blocks, one GHZ control and one residual qubit per block. The six residual qubits are fixed by four signed five-qubit-code checks extended by identity and by $-X^{\otimes6},-Z^{\otimes6}$. Their minimum nontrivial stabilizer weight is four. The one-qubit Clifford $C=(I-\mathrm i(X+Y+Z))/2$ cycles the three axes and has $C^3=-I$. The calculation verifies that $C^{\otimes6}$ fixes this particular state with phase one. The initial conditional action at block $i$ is $C^{t_i}$. The correction from the all-ones shift changes it to $C^{3t_i-1}=(-1)^{t_i}C^{-1}$. Both allowed GHZ control sectors have even weight. The phase is therefore preserved and one common frame works on every control string. All complex operations in this check have exactly representable small Gaussian integer parts, with powers of two cleared before comparison.

These examples test the specific mechanisms. They do not establish the general result by enumeration.

## Prior results checked

* [Zeng, Cross and Chuang, Lemma 9, page 8](https://arxiv.org/pdf/0706.1382#page=8) and [Chen, Chung, Cross, Zeng and Chuang, Theorem 1, page 4](https://arxiv.org/pdf/0801.2360#page=4) give related restrictions on the actual column unitaries for corresponding positions of multiple copies of a code. See the latter paper's [definition on page 3](https://arxiv.org/pdf/0801.2360#page=3) of the group preserving the tensor power of the projector. The broader-sounding sentence in [Zeng, Chen and Chuang, page 10](https://arxiv.org/pdf/0712.2084#page=10) cites this same 2008 theorem through its reference 16. These are important special-case precedents. Here the code need not factor into identical copies and the physical claim is existence of a replacement agreeing on the input code.
* [Jochym-O'Connor, Kubica and Yoder](https://arxiv.org/abs/1710.07256) use disjointness to bound the logical Clifford-hierarchy level. [Anderson, Sections 6 and 8](https://arxiv.org/pdf/2212.05398#page=14) discusses groups in that hierarchy and transversal gate constraints. These logical restrictions and the physical bounded-propagation replacement answer different questions.
* [The prime-dimensional block obstruction, Theorem 1, page 2](https://arxiv.org/pdf/2611.29430#page=2) takes block Clifford operations and asks about realization of the entire logical Clifford group. The disjoint-block reduction here allows arbitrary unitary factors.
* [Wang and Zhang, Theorem 1, page 2](https://arxiv.org/pdf/2610.06402#page=2) includes the first four qubit hierarchy levels among generalized semi-Clifford gates and gives higher-level counterexamples. See also [the independent level-four result](https://arxiv.org/abs/2609.38751). The common-basis condition in [frame.md](frame.md) has to be checked when applying that proof beyond the established inclusions.

This comparison is limited to the sources located in the review. The block proof makes no claim about arbitrary overlapping layers with intermediate spaces outside stabilizer codes.

OpenAI Codex assisted with proof development, source review and verification.
