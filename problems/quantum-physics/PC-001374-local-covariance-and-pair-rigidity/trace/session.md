# Research session excerpts for PC-1374

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I separated the general input-data question from an explicit family where rank computation is unnecessary. Checking the two lifts in Schmidt coordinates produced an additive conserved observable. The flat branch was compared with the existing component theorem.

## Earlier working manuscript

## Algebra and correlations
The dimension of a finite operator algebra divided by the square of the ambient dimension is squeezed between the square and first power of the relative largest block. Generate the algebra from the covariance kernel. For nonflat entangled pairs, decompose each local term by supports of centered operators on the individual pairs. Hermiticity at the two lifts of a support forces modular commutation, an obstruction not visible in a Schmidt-rank count.

## Recorded events in the coordinating session

**2027-01-01 02:59:05 UTC** · Problem and sources

    Read PC-001374 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/68.json. State-space criteria for exact quantum many-body scar realizability

**2027-01-01 02:59:44 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-1374 and PC-001374. Search hits by issue number: 6438, 1374, 2091.

**2027-01-01 03:00:46 UTC** · Literature and priority check

    Moudgalya Motrunich inverse scar algebra largest irreducible block commutant dimension spectral criterion family two local covariance theory 2026 exact | Sources requested https://arxiv.org/abs/2011.09486 https://arxiv.org/abs/2209.03377 https://arxiv.org/abs/2209.03377 | Document searches https://arxiv.org/pdf/2011.09486 irreducible

**2027-01-01 03:01:16 UTC** · Literature check

    quantum many body scars parent algebra maximally entangled pairs thermofield double finite temperature eigenstate condition local Hamiltonian parent covariance matrix · https://arxiv.org/abs/1802.01198

**2027-01-01 03:01:33 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:03:13 UTC** · Manuscript review

    The real covariance kernel captures Hermitian parents, after which complex spans are appropriate. Centered strings on distinct pair sets have orthogonal images. Two possible lifts must be complementary. Holding all but one nonflat site fixed yields the stronger fraction bound 1−1/q. The last product criterion explicitly uses #6438.

## Revision · 2027-01-01 06:01:40 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17729#issuecomment-8273048184)

Made the nonflat matched-pair obstruction the principal result, cited covariance reconstruction and identified what equation (1) still requires.

Rigidity for separated matched pairs with full Schmidt rank. Classification for general families without generating the parent algebra remains open.
