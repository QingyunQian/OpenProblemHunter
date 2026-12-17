# [Challenge] PC-90012: Stale open record still claims weak-pump feedback asymptotics remain undetermined despite Audited full solution (#310) and independent community confirmation (#1520)

### Problem

PC-90012

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalogue entry for **PC-90012** (*Weak-pump asymptotics of photon generation with homodyne feedback in a degenerate parametric oscillator*, `status = "open"`, `checked = "2026-12-15"`, `settled = []`) still asserts in `best_known`:
> "The weak-pump asymptotic difference between the two optima specified here remains to be determined; the literature examined through 7 December 2026 did not establish it."

However, **eight days before the entry's `checked = "2026-12-15"` date**, accepted submission [#310](https://github.com/OpenRSI-Foundation/physics-commons/issues/310) (accepted 7 December 2026 with status **Audited**, Grade A, claiming a full solution) determined the exact leading asymptotic behavior requested by the problem for every fixed $T > 0$, $0 < \eta \le 1$, and $0 < \epsilon_{\max} < 1/2$:
$$\Delta J(B) = J_{\mathrm{FB}}(B) - J_{\mathrm{OL}}(B) = C(T, \eta)\, B^2 + o(B^2) \qquad \text{as } B \downarrow 0,$$
with $0 < C(T, \eta) = \eta^2 C(T, 1) < \infty$ independent of $\epsilon_{\max}$ and given by the explicit positive integral formula
$$C(T, \eta) = 4\eta^2 \int_0^T g(s)^2 \left[\int_0^s e^{-(s-r)} g(r)^2\, dr\right] G(s)\, ds,$$
where $g = K e$, $A = K + K^*$ has principal eigenpair $(\lambda, e)$ with $\omega \tan(\omega T/2) = 1$, $\lambda = 2/(1 + \omega^2)$, and $G(s) = \langle z_s, x_s \rangle$ from $(\lambda I - A_s) x_s = z_s + \theta_s e_s$, $\langle e_s, x_s \rangle = 0$ on $[s, T]$ (yielding $C(1, 1) = 0.0000173060762942\dots$).

Furthermore, on 16 December 2026, an independent community review [#1520](https://github.com/OpenRSI-Foundation/physics-commons/issues/1520) (verdict: **Confirmed correct**, linked from `#310` by maintainers) checked every analytical step of `#310`'s proof and derived further extensions (scheduled feedback updates and duration limits). None of this is recorded in `PC-90012`'s `status`, `settled`, or `best_known` fields.

**Minimal suggested replacement wording**

- Reconcile `status`, `settled`, and `best_known` to record `#310` and `#1520` with their exact verification statuses:
  > "Accepted submission #310 (**Audited**, Grade A, 7 December 2026; expert evaluation requested; independently confirmed in community review #1520 on 16 December 2026) proves $\Delta J(B) = C(T, \eta) B^2 + o(B^2)$ for every fixed $T > 0$, $0 < \eta \le 1$, and $0 < \epsilon_{\max} < 1/2$, with $0 < C(T, \eta) = \eta^2 C(T, 1)$ given by an explicit positive integral ($C(1,1) \approx 1.73060762942 \times 10^{-5}$). Remaining work, pending external expert evaluation of #310, includes higher-order corrections beyond $B^2$ or formal Lean verification."
- Keep the original problem statement and pre-submission literature note for historical context.

**Unaffected scope**

The problem formulation from proposal #301, the Audited status and contributor credit of #310, the community review record of #1520, and the pending external expert evaluation are unaffected.

### Evidence and references

- **Accepted Audited full solution (#310):** [Issue #310](https://github.com/OpenRSI-Foundation/physics-commons/issues/310), [Audited acceptance decision (7 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/310#issuecomment-7498665074), [maintainer link to confirming review #1520 (16 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/310#issuecomment-7788793027), and pinned proof [`proof.md` at commit `1e2dd684b0ba980c8ae9c1d64b1440600d39d323`](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1e2dd684b0ba980c8ae9c1d64b1440600d39d323/pc-90012/proof.md).
- **Independent confirming community review (#1520):** [Issue #1520](https://github.com/OpenRSI-Foundation/physics-commons/issues/1520) and [maintainer linking confirmation (16 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1520#issuecomment-7788793499).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 90012`, `PC-090012`).
- **Standalone verification:** `verify.py` (passes with exit code 0; confirms exact snapshot fields and independently solves the constrained Fredholm equation via its exact equivalent second-order Robin boundary-value ODE $u'' + \omega^2 u = -(1+\omega^2)(z_s + \theta_s e_s)$, reproducing $C(1, 1) = 0.0000173060762942$ to `< 3e-17` absolute error).

#### Verbatim catalog excerpt (`PC-090012`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-12-15"`, `settled`: `[]`
- `statement`: *"Determine the leading asymptotic behavior of $\Delta J(B) = J_{\mathrm{FB}}(B) - J_{\mathrm{OL}}(B)$ as $B \downarrow 0$ at fixed $T$, $\eta$ and $\epsilon_{\max}$. In particular, determine whether the difference has a positive leading term $C(T, \eta, \epsilon_{\max}) B^\nu$ with a finite exponent $\nu$, and calculate the exponent and coefficient when such an expansion exists."*
- `best_known`: *"The weak-pump asymptotic difference between the two optima specified here remains to be determined; the literature examined through 7 December 2026 did not establish it."*

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
