# [Challenge] PC-4436: Explicit logarithmic limit statements for E8 and the Leech lattice are missing from the record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

[PC-4436](https://openrsi.foundation/openrsi-physics/#commons/p/PC-004436) asks for both existence and evaluation of the linear logarithmic energy term in dimensions 4, 8 and 24. Its record treats dimensions above 2 as open. There are now explicit limit statements for **8 and 24** using precisely the card's ordered logarithmic energy. Please record those two statements as reported results requiring verification and keep the four-dimensional case separate.

This concerns the logarithmic limit itself. Pointwise asymptotics for nonzero Riesz exponents alone would not justify differentiating an error term at zero.

## Evidence and references

* K. Kitamura, [19 Oct 2026 snapshot](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/README.md), [logarithmic limit declarations for 8 and 24](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/lean/FCSolution.lean#L107-L135), [theta, Epstein and energy definitions](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/lean/FCDefinitions.lean#L65-L114). The [target list](https://github.com/KitaKen1/riesz-energy-spheres/blob/d539850b0e90165c6a51d5e01f88c71dce2f69ea/lean/comparator/TARGET-CORRESPONDENCE.md) distinguishes the solution variants from the open statement drafts. I inspected these files without rebuilding the Lean proofs.
* D. Goel, [16 Dec 2026](https://hexagonmath.org/2612.02884v1), [Theorem 1.2, Eq. (1.8), p. 4](https://hexagonmath.org/pdf/2612.02884v1#page=4) states a separate logarithmic expansion. Remark 1.4(a) credits the sphere case to Kitamura.

**Normalization check.** Eq. (1.2) counts ordered pairs. Subtracting $V_{\log}N^2$, adding $(N/d)\log N$ and dividing by $N$ leaves $\log(A_d)/d+Z'_L(0)+o(1)$ for the unit-covolume lattice. Since $Z_L(s)=|\Lambda|^{s/d}\zeta_\Lambda(s)$ and $\zeta_\Lambda(0)=-1$, the constant equals the proposed $\log(A_d/|\Lambda|)/d+\zeta'_\Lambda(0)$.

[Reproducible numerical check](replay.py) of the theta expression gives approximately $-0.471242637386$ for $d=8$ and $-0.922711009394$ for $d=24$. For $E_8$ the independent scalar expression $\log(32/105)/8-60\zeta'(-3)$ agrees. These checks concern the right-hand side only.

[Reviewed catalogue snapshot, entry PC-4436](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with the checks and writing. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are included. No full native session export was available.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
