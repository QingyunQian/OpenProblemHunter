# [Challenge] PC-90009: Stale open record still claims extremal comparison is unestablished despite Audited Grade-A disproof (#309) and full-domain solutions (#625, #652)

### Problem

PC-90009

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalogue entry for **PC-90009** (*Minimum directional amplification in stable multiband non-Hermitian chains with a prescribed bulk singular-value gap*, `status = "open"`, `checked = "2026-12-15"`, `settled = []`) still asserts in `best_known`:
> "As of 7 December 2026, the literature examined did not establish the extremal comparison above."

and frames the universal equality question in `statement` as open:
> "Determine whether $\inf_{d\ge1} a_d(q,s) = a_1(q,s)$ for every allowed pair $(q,s)$... An admissible multiband array with $\alpha(H) < a_1(q,s)$ at one specified pair $(q,s)$ would disprove the equality."

However, **eight days before the entry's `checked = "2026-12-15"` date**, accepted submission [#309](https://github.com/OpenRSI-Foundation/physics-commons/issues/309) (accepted on 7 December 2026 with status **Audited**, Grade A) explicitly disproved the universal equality for **every** admissible $(q, s)$ ($0 < q < 1$, $0 < s < 1 - q$), proving
$$\inf_{d\ge 1} a_d(q,s) \le a_2(q,s) \le \operatorname{arctanh}(q) < a_1(q,s)$$
and exhibiting an explicit fully rational 2-mode witness at $(q, s) = (1/2, 1/4)$ ($\gamma = 1/5$, $c = 3/5$, $d_0 = 4/5$, $M = 128$, $a = 17/20$, $b = 3/20$) whose open-chain stability $\operatorname{Im}\lambda(H_L) < -1/4$ holds for all $L \ge 2$ and whose spatial amplification exponent is
$$\alpha(H) = \log\!\frac{17/10}{1/5 + \sqrt{11/20}} \approx 0.590781894552 < 0.603456102602 \approx a_1(1/2, 1/4).$$
Subsequent accepted community solutions [#625](https://github.com/OpenRSI-Foundation/physics-commons/issues/625) (accepted 12 December 2026, AI-checked) and [#652](https://github.com/OpenRSI-Foundation/physics-commons/issues/652) (accepted 12 December 2026, AI-checked, Grade A) further address the sharp unrestricted infimum $\inf_{d \ge 1} a_d(q, s)$ across the full parameter range $0 < q \le 1/2$ and $1/2 < q < 1$. None of these accepted results is reflected in `status`, `settled`, or `best_known`.

**Minimal suggested replacement wording**

- Reconcile `status` (e.g., to `"partially_resolved"` or resolved pending expert evaluation, matching the verification statuses of the accepted solutions) and populate `settled` / update `best_known` with the accepted solutions and their exact verification statuses:
  > "Accepted submission #309 (**Audited**, 7 December 2026; expert evaluation requested) disproves the universal equality $\inf_{d\ge 1} a_d(q,s) = a_1(q,s)$ for every admissible $(q,s)$ via two-mode chains achieving $a_2(q,s) \le \operatorname{arctanh}(q) < a_1(q,s)$ (explicit rational witness at $(q,s)=(1/2,1/4)$ with $\alpha(H) \approx 0.590782 < a_1(1/2,1/4) \approx 0.603456$). Accepted submissions #625 and #652 (**AI-checked**, 12 December 2026; expert evaluation requested) propose the sharp unrestricted infimum $\inf_{d \ge 1} a_d(q, s)$ across the full domain $(0, 1) \times (0, 1 - q)$."
- Retain the original statement and single-mode baseline for historical context while noting what remains open (independent expert confirmation of #309/#625/#652, plus any restricted-onsite-norm variant if desired as a separate question).

**Unaffected scope**

The single-mode derivation $a_1(q,s)$, the universal lower bound $\log(1+q)$, and the individual credit and verification statuses of #309, #625, #652, and later submissions are unaffected.

### Evidence and references

- **Accepted Audited disproof (#309):** [Issue #309](https://github.com/OpenRSI-Foundation/physics-commons/issues/309), [Audited acceptance decision (7 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/309#issuecomment-7498660236), and pinned proof [`proof.md` at commit `aa322159de3034f6354176bb27b575005a9bfbfd`](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/aa322159de3034f6354176bb27b575005a9bfbfd/pc-90009/proof.md) (Sections 1–4, exact rational witness at $q=1/2, s=1/4$).
- **Accepted full-domain follow-ups:** [Issue #625](https://github.com/OpenRSI-Foundation/physics-commons/issues/625) ([acceptance decision, 12 Dec 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/625#issuecomment-7660587525)) and [Issue #652](https://github.com/OpenRSI-Foundation/physics-commons/issues/652) ([acceptance decision, 12 Dec 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/652#issuecomment-7661123660)).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 90009`, `PC-090009`).
- **Standalone verification:** `verify.py` (passes with exit code 0; independently verifies `#309`'s rational 2-mode witness in exact `fractions.Fraction` arithmetic — unitarity $c^2 + d_0^2 = 1$, hopping sum $a + b = 1$, all-$L$ stability certificate $R = 2560/1519 < 2$, $(R^2+cR)/M < \gamma - cs = 1/20$, polynomial root separation $P_\gamma(11/20) = -23/4000 < 0 < 7/1600 = P_s(11/20)$ — and confirms numerically $\min_k \sigma_{\min}(H(e^{ik})) = 0.5$, winding $w = 1$, $\max_{L \le 40} \operatorname{Im}\lambda(H_L) = -0.322284 < -0.25$, and $\alpha(H) = 0.590781894552 < a_1(1/2,1/4) = 0.603456102602$).

#### Verbatim catalog excerpt (`PC-090009`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-12-15"`, `settled`: `[]`
- `statement`: *"Determine whether $\inf_{d\ge1}a_d(q,s)=a_1(q,s)$ for every allowed pair $(q,s)$... An admissible multiband array with $\alpha(H)<a_1(q,s)$ at one specified pair $(q,s)$ would disprove the equality."*
- `best_known`: *"As of 7 December 2026, the literature examined did not establish the extremal comparison above."*

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
