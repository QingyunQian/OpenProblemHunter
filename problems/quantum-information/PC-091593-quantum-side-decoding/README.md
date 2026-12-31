# PC-91593 · Matching redistribution exponents with noncommuting receiver side information and arbitrary quantum target sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can shared entanglement and free feedback match the non-signalling exponent for quantum state redistribution?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/)

**Partial result**

If RB is a direct sum over orthogonal reference sectors of pₓ ρₓ ⊗ σₓ, and the target R(BC) is supported on matching orthogonal sector pairs Rₓ ⊗ Yₓ with no coherence between sectors, then f_EA ≥ (1−e⁻¹)²e⁻⁴ f_NS / [4(m+2)²] for m worst-case forward bits. Thus the strong converse exponents coincide at every rate. A spectral allocation of the forward budget combines a quantum decoder for a list of effects with a state-splitting subroutine.

Arbitrary reference–receiver correlations within the initial sectors and overlapping target sectors remain open. The effective channel used to upper-bound an NS protocol need not be implemented by the EA protocol. All auxiliary dimensions are finite but can be very large.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778)

[1] [Problem proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). George, Berta and Tomamichel, [Rényi quantum conditional mutual information](https://arxiv.org/abs/2612.34883v1), Section 6 for forward-message domination and Appendix A for the splitting comparison.

[2] Soga, [#16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) and [coherent list proof](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593/half.md). Cao, [#16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333) and [fixed projector proof](https://github.com/gitchw/physics-commons-contributions/blob/b971bba60af18e4753e4c0909371937c894dc6cc/pc91593/proof.md).

[3] Harrow, [Coherent Communication of Classical Messages](https://arxiv.org/abs/quant-ph/0307091). For the classical compression problem with quantum side information see Cheng, Hanson, Datta and Hsieh, [Non-Asymptotic Classical Data Compression with Quantum Side Information](https://arxiv.org/abs/1803.07505).

## Prior work on this problem

[Soga #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) treats product-diagonal marginals and [Cao #16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333) treats locally flat projector sectors with classical receiver side information. The present proof allows noncommuting receiver states and arbitrary, possibly nonflat, target blocks with matching orthogonal sector labels. It does not subsume their general overlapping-label cases or sharpen their constants.
