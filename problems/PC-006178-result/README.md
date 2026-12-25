# PC-6178 · An exact square-root time lower bound for star routing with arbitrary measurable controls

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Near-square-root star-graph qubit routing lower bound with arbitrary time dependence](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178)

**Full solution**. The register swap in the question for every even $`N\ge2`$, without a minimum time step, variation bound, or smoothness requirement.

I obtain $`T\ge(7\log 2/32)\sqrt N`$ at the stated error. In the normalized Choi state the entropy rate is controlled by the root sum of squares of the incident strengths. The key estimate bounds the second moment of a conditional log density by two for a qubit mediator. Regularizing the entropy before differentiating handles zero Schmidt values and measurable controls.

References are mathematical copies used to test the unitary. There is no extra workspace in the protocol. The bound also works with arbitrary integrable terms internal to each side of the cut. It does not assert that the square-root time is achievable.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

[Original session extracts and separate revision tests](trace/record.md). The additional derivation is dated in [proof.md](proof.md#additional-derivation-25-december-2026).
