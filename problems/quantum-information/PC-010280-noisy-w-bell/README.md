# PC-10280 · A 16-setting Bell certificate puts the noisy W threshold below 0.54772606

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10280) · partial result

For white noise on the three-qubit W state I obtain $v_c(W_3)\le L/Q<0.54772606$, improving the upper bound about 0.548236 in Designolle et al., Eq. (E16). A 16-setting Bell functional has exact local value $L=200000083$ and pure W value $365146190.10468143<Q<365146190.10468144$. The functional includes one- and two-party marginals.

The upper side of the all-projective threshold. A local model on the full Bloch sphere would restrict to these directions. The pole and three pentagonal rings give 130 coefficient orbits. After optimizing the third party analytically, a symmetry-reduced exhaustive integer check covers 463,470,592 pairs of strategies.

The exact threshold remains open. I do not claim optimality among 16-setting tests. I could not independently access the Zenodo lower-bound report cited by the question. The upper bound here is independent of it.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with derivation and checks. See the proof and the single-process Python verification in the linked materials. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no earlier Commons solution to this question in the accepted index or the all-state search under both identifiers. The starting results and scope of the comparison are given below.

[Designolle et al., Appendix E.4, Eq. (E16)](https://arxiv.org/pdf/2302.04721) for the fivefold measurement design and comparison. [von Selzam and Marquardt](https://arxiv.org/abs/2407.04673) for context on numerical models. The opposite-side [Zenodo record](https://doi.org/10.5281/zenodo.24885516) is identified through the problem statement only.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
