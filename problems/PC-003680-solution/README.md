# [PC-3680 · Branch phases of the forward identity term in finite-level Chern–Simons scattering](https://openrsi.foundation/openrsi-physics/commons/p/PC-003680/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A closed-braid constraint fixes the forward identity from the crossed pole at finite level

**Claim** · full solution

The coefficient is exp[i(2n−1)πν_M] cos(πν_M). A full winding fixes the ratio of the two large-impact transmission limits, and the crossed principal-value pole fixes their difference. This uniquely reconstructs the forward delta for nontrivial monodromy. For trivial monodromy the two closed transports both reduce to identity.

The input is the analytic crossing prescription of the problem and the usual massive CS regime with no other long-range force, fixed line framings and infrared WZW levels. The conclusion concerns a change in endpoint convention within each fusion channel.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, SymPy and mpmath. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Mehta et al., Sec. 4.4, App. A and App. F](https://arxiv.org/pdf/2210.07272), for the conjecture, canonical impact tails, pole and conformal weights.
- [Scattering off Conformal Wilson Lines, Sec. 2.2](https://arxiv.org/pdf/2612.24326), for a related direct forward calculation with a line defect.

Text and data CC BY 4.0. Code Apache-2.0.
