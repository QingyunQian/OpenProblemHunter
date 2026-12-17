# [Challenge] PC-280: The two-sided POVM record misses accepted #780 and a stronger preprint

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

[PC-280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000280) lists Bell-local models through about 0.4553 and 1/2. Its qualification about the steering threshold is correct. The missing piece is **direct Bell locality with arbitrary finite qubit POVMs at both sites above 1/2**. The project has already accepted an improvement under Problem 104. A December preprint reports a further quantitative bound.

Please cross-link the accepted result and add the preprint with its separate verification status. Keep open whether the general-measurement threshold is strictly below the projective one.

## Evidence and references

1. B. Chen, [Problem 104, #780](https://github.com/OpenRSI-Foundation/physics-commons/issues/780), [accepted as AI-checked on 13 Dec 2026 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/780#issuecomment-7679451807). The construction gives $2501/5000=0.5002$ self-contained and $501/1000=0.501$ with the cited projective input. Both are two-sided, full-outcome local models on the same singlet plus white noise.
2. D. Goel, [Hexagon 2612.01720v1, 13 Dec 2026](https://hexagonmath.org/2612.01720v1). [p. 1](https://hexagonmath.org/pdf/2612.01720v1#page=1) identifies $W_2(v)=(1-v)I/4+v|\Psi^-\rangle\langle\Psi^-|$. In [Theorem 1.4, p. 5](https://hexagonmath.org/pdf/2612.01720v1#page=5), the relevant entry is $G\times G$ (arbitrary POVMs on both sides). The larger $G\times B$ entry assumes binary projective measurements at one site.

**Arithmetic check.** Starting with the paper's $R_0=0.6888$ and using $M_b(R)=R(1/2+b)/(R+b)$, applying $M_{17/20}$ once gives $23247/38470$ and twice gives $627669/1118930=0.560954662043\ldots$. This checks the two steps and measurement classes. I did not re-run the Appendix A projective certificate. The accepted #780 result alone already warrants updating the record.

[Reviewed PC-280 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
