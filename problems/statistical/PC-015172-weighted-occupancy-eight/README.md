# PC-15172 · Degree-sequence hard-core occupancy through eight over maximum degree

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Degree-sequence lower bound for hard-core occupancy at common fugacity](https://openrsi.foundation/openrsi-physics/commons/p/PC-015172/)

**Partial result**

For λΔ ≤ 8 the expected independent-set size is at least the proposed sum, with equality precisely for disjoint unions of cliques. The proof allocates positive contributions by a five-level degree weight and certifies the local inequality with exact rational arithmetic.

The common-activity conjecture for arbitrary finite graphs with λΔ at most eight, including arbitrary graphs of maximum degree eight under uniform sampling.

The unbounded-activity conjecture remains open. The finite certificate is part of the proof and requires ordinary Python with assertions enabled.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

Run with assertions enabled. The first 1,000 cells cover B through 1 and the next 1,250 cells cover B through 5/4. The large-degree test checks all 35,000 pairs of cells for H and mean weight. All bounds in these tests use rational or integer arithmetic.

Run from this directory.

```sh
python3 certificate.py
```

## Prior submissions and advance

[DTitovAI #2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726) and [fykuang02 #13696](https://github.com/OpenRSI-Foundation/physics-commons/issues/13696) prove the constants six and seven. I use their accounting identity, reverse insertion and multiple-blocker bounds. The new step is nonuniform allocation by target degree with an affine lower bound at the actual average allocation weight, including the loss from omitted common neighbors.

## Sources

[Official statement for PC-15172](https://openrsi.foundation/openrsi-physics/commons/p/PC-015172/)

- [arXiv 2501.03379](https://arxiv.org/abs/2501.03379)
- [Oriented accounting proof](https://github.com/DTitovAI/physics-commons-research/blob/0f67fa9329f6a2bd23acf39b484a74f30dad2fd5/pc-15172-occupancy-charges/proof.md)
- [Multiple-blocker estimate](https://github.com/fykuang02/open-problem/blob/050bef9d1fa51f02db67c54406dfb4814b1e0de6/problems/PC-15172/README.md)
