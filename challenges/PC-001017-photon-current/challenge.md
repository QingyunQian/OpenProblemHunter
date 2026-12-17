# [Challenge] PC-1017: The only settled entry uses a protophobic X17 current instead of the specified electromagnetic one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

[PC-1017](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001017) fixes the interaction to kinetic mixing with the electromagnetic current throughout the mass–mixing plane. Its sole “Already settled” entry describes the exclusion of a protophobic vector at 17 MeV. This is a different coupling assignment. Even at the same mass and electron coupling the production rates need not agree.

Please replace that entry with the direct visible dark-photon exclusion contour from FASER, or show the X17 result separately as a different model. The remaining task is to test the part of the specified plane outside the applicable exclusions.

## Evidence and references

**Coupling check.** Write the quark couplings in units of $e$. Eq. (1) in [FASER, arXiv:2308.05587v2, 20 Dec 2023, p. 3](https://arxiv.org/pdf/2308.05587#page=3) gives $(\epsilon_u,\epsilon_d)=(2\epsilon/3,-\epsilon/3)$ up to an overall sign. Therefore the vector charges at zero momentum satisfy

$$
\epsilon_p=2\epsilon_u+\epsilon_d=\epsilon,\qquad
\epsilon_n=\epsilon_u+2\epsilon_d=0.
$$

[FASER's X17 analysis, arXiv:2611.03904, 2 Nov 2026, p. 3](https://arxiv.org/pdf/2611.03904#page=3) instead imposes $\epsilon_p=0$, or $\epsilon_d=-2\epsilon_u$. The only common value on the kinetic-mixing line is $\epsilon=0$, outside the benchmark. The shared electron–positron signature cannot identify the two models.

**Direct replacement.** The [dark-photon search](https://arxiv.org/abs/2308.05587) already reports the relevant 90% confidence exclusion in [Fig. 7(a), p. 16](https://arxiv.org/pdf/2308.05587#page=16). Its reach overlaps the requested window, roughly 10–80 MeV and mixing of order $4\times10^{-6}$ to $2\times10^{-4}$ (p. 14). Use the contour itself, since these projections do not exclude the entire rectangle.

[Reviewed catalogue snapshot, entry PC-1017](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
