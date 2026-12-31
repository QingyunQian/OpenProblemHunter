# PC-2053 · What a parabolic point-contact exponent determines on a closed network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact parabolicity of the eigenfunction multifractal spectrum at the integer quantum Hall transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-002053/)

**Partial result**

For a single contact the averaged intensity moment is exactly $\mathbb E[F_q F_{1-q}]$ for the closed eigenfunctions, where $F_q=D^{q-1}\sum_i p_i^q$ in dimension $D$. The desired closed moment is instead exactly a moment of the total dwell norm. Even the full parabolic family of complementary exponents, orthonormality and analytic Weyl symmetry together cannot fix the closed exponents. I construct explicit orthonormal ensembles demonstrating the obstruction and give a sufficient concentration test.

The examples distinguish the information content of the observables. They are orthonormal bases and do not claim to be eigenbases of the critical local network. The finite-volume identities apply to the phase-randomized Chalker–Coddington network.

## Reproduction

Run python3 verify.py with the standard library. It verifies the Clifford signs used to construct whole orthonormal bases and checks the moment envelopes, minimizers and symmetry on rational meshes. The asymptotic argument is analytic.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002053/)

[1] [Multifractality at the Integer Quantum Hall Transition: Acquittal of the Parabolic Law](https://arxiv.org/pdf/2606.21679), especially (4) and (7)–(10).

[2] [Point-Contact Conductances from Density Correlations](https://arxiv.org/pdf/cond-mat/0010005), on the phase-resonance Jacobian and its intensity factor.

[3] [Statistics of delay times in mesoscopic systems as a manifestation of eigenfunction fluctuations](https://arxiv.org/abs/cond-mat/0411576) for the earlier connection of closed intensities and delay times. See also the [discussion of the claimed resolution](https://github.com/OpenRSI-Foundation/physics-commons/issues/582) and [the scope of the former formal target](https://github.com/OpenRSI-Foundation/physics-commons/issues/4850). The contribution here is the joint-moment obstruction and a sufficient fluctuation criterion in this formulation.
