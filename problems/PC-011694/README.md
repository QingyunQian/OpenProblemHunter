# PC-11694 · Local stability of the string-net mapping via Weyl moments and a signed extension theorem

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11694) · partial result

On a square coarse lattice I construct a global reference satisfying the exact bootstrap and fragment conditions under a local fourth-moment test. With $\alpha_x=\operatorname{Tr}(\rho W_x)$ in common local Weyl frames, let $\kappa$ bound $1-\sum_x|\alpha_x|^4/\sum_x|\alpha_x|^2$ on the specified windows and fragments. For sufficiently small defects the circuit from the exact theorem gives interior trace-norm error at most $8\sqrt{\kappa}$, independent of sample size and local dimensions, including composite dimensions. A second result replaces the moment condition by bounded coarse dimension and asymptotic periodicity of bulk marginals.

The quantitative theorem gives an explicit sufficient regime for approximate A0, A1 and overlapping boundary fragments. Small local entropy defects are converted into exact identities by a recovery obstruction. A finite rectangular sweep establishes global consistency, including phases. No projection is performed on the actual input.

The construction of the exact reference is independent of the exact circuit theorem. The circuit conclusion invokes the latter with its fixed geometry and ancillary registers, without independently proving it. The entropy and fragment errors alone have not been shown to imply either extra hypothesis.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). GPT-6.3 Astra assisted with the qubit and compactness arguments and checks. Standard-library Python suffices for the finite tests. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

I found no prior Commons solution under either identifier. The background on exact extension and on the purity-normalized statistic is cited in the materials. The added steps are robust rounding, a signed extension with quantitative local error control, and a separate compactness argument.

[Kim and Ranard, Definitions 4–6 and Theorem 1](https://arxiv.org/pdf/2405.17379), [Fawzi and Renner](https://arxiv.org/abs/1410.0664), [Leone et al.](https://arxiv.org/pdf/2106.12587), [Hostens et al.](https://arxiv.org/abs/quant-ph/0408190), [Kim, Kitaev and Ranard](https://arxiv.org/pdf/2611.39255).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Further sources and verification details](sources.md)
