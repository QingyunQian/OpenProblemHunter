# PC-90485 · A convergent LP with all-pure-state lower witnesses and an attaining ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90485) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The answer is the absolutely convergent series in Section 1 of [proof.md](proof.md). It applies to arbitrary generalized Bell arrays, including faces. A finite step gives a twirled ensemble and a separate bound for all competing decompositions. Section 5 specifies an exact finite ensemble by a coordinate limit. Section 6 also gives formulas on two-label edges and a region of the noncommuting qutrit face.

### Run the small examples

Use Python 3.12 with NumPy and python-flint 0.9.0. Run `python3 -B verify.py`. The LP uses rational simplex pivots with Bland tie breaking. Entropy intervals come from ball arithmetic. The rational endpoints in [check_output.txt](check_output.txt) take precedence over rounded decimal displays. The sampled edge and twirl checks use floating point. None of these examples is required by the proof.

In [roof.py](roof.py), call `certificate(d,labels,p,N)` with distinct occupied label pairs, positive rational weights as fraction strings summing to one, and a positive integer resolution. It returns the number of rays modulo fourth-root phases, the dual, positive-weight seeds, and lower and upper endpoints. A seed record contains weight, probabilities, cost upper bound and pairs of integers giving unnormalized complex coefficients. Use the normalized state and its uniform twirl. The code stops if ball diagonalization does not certify the required precision within 2048 bits. The theorem uses algebraic eigenvalue isolation in that case. No fast large-support evaluation is claimed. The coordinate limit and analytic proofs do not depend on the implementation.

Original proposal [#3616](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616) by Qingyun Qian. The known qutrit edge and isotropic benchmarks are background. The submission concerns single-copy formation.

Text and data under CC BY 4.0. Code under Apache-2.0.
