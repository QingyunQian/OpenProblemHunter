# Verification of the reduction for arbitrary supports

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [entropy reduction](../entropy.md) uses a representative per joint eigenvalue tuple. This removes the affine-support condition from that part of the argument. The initial input is the [difference theorem](../differences.md), and the principal quantitative inputs are the [matrix estimate](../rank.md) and a bound for binary trilinear forms.

In [Cohen and Moshkovitz, Theorem 1, page 3](https://arxiv.org/pdf/2102.04657#page=3) the geometric-to-analytic inequality requires a finite field of size greater than two. Their slice-to-geometric inequality holds over all perfect fields. The reduction uses the former inequality over the four-element field in its [Proposition 4.1 form, page 12](https://arxiv.org/pdf/2102.04657#page=12), and the latter over the binary field. Section 4 of the reduction supplies the comparison of analytic ranks in these two fields.

## Selected milestones

Times are UTC on 29 December 2026. Research intervals are approximate.

| Time | Work |
|---|---|
| 11:12–11:17 | Investigated the quadratic labels on the kernel of the lowest bits of the original phases. Taking two differences on a four-point subset of the support gives an odd signed sum in the positions selected by the bilinear polarization. Its sign is the value of an affine form. |
| 11:17–11:21 | Combined the rank bound on these signs with entropy of the four translated label tuples. Averaging over the four-point intersections and using an information set of each linear image gives a linear analytic-rank bound. Checked the field restriction in the cited theorem and used the four-element extension. |
| 11:21–11:25 | Worked out the explicit rank constants and the simultaneous restriction in the input and output spaces. The resulting normalized exponents have independent linear lowest bits and still realize the corresponding integer bits on a large set. |
| 11:27:15–11:27:26 | Ran the [finite checks](../check_entropy.py) with assertions enabled on a remote CPU. The [recorded output](../entropy.txt) ends with PASS. |

From the parent directory use Python 3.10 or later and its standard library.

~~~sh
python3 -IB -Werror check_entropy.py
~~~

The test enumerates the 2,048 odd-valued additive quadratics modulo eight on three binary inputs and verifies the polarization formula for the sign constraint. It checks the four-point density inequality for all 256 subsets of the three-dimensional binary space and the information-set estimate at one weight parameter for all 512 binary $3\times3$ matrices. It verifies the analytic-rank comparison on all 256 binary $2\times2\times2$ tensors and the rational estimates in the proof of the constants. The script does not establish the external geometric-rank theorem, the asymptotic tower hypotheses or the full argument for all dimensions.

OpenAI Codex assisted with source review, proof development and verification.
