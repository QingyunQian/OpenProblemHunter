# [Challenge] PC-1133: Reconcile the open quantum ping-pong record with accepted solutions #900 (Machine-verified) and #850

### Problem

PC-1133

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalog entry for `PC-1133` still carries `status: "open"`, its `still_open` field still asks the entire existence question verbatim (*"Can the unitary evolution $i\partial_t\psi=(-\Delta+V)\psi$ have a solution with $\|\psi(0)\|_2=1$ and $\lim_{R\to\infty}\sup_{t\ge 0}\int_{|x|>R}|\psi(t,x)|^2\,dx=0$?"*), and its `settled` list omits **both** accepted community solutions already recorded in `community_solutions` on the same page: `#900` (`Machine-verified`, Grade B, passing the official Lean 4 checker at Level A / Milestone L4 with `accepted 1/1: ['exists_quantum_ping_pong']` via the explicit 1D witness $V(t, x) = (6 + e^{-32t})(1+x^2)^{-1} - 8(1+x^2)^{-2}$) and `#850` (`AI-checked`, Grade B, written proof for every dimension $d \ge 1$ using a smooth bounded nonnegative potential with expanding compact support $O(\log(e+t)f(t))$). Furthermore, inspecting the cited `still_open_source` (`AIM/problems/445-positive-time-dependent-potential-localization.md`) clarifies the exact boundary between what is now settled and what remains open: AIM Problem 445 specifically imposes **$V \ge 0$**, **uniform fixed-ball compact support** $\operatorname{supp} V(t, \cdot) \subset B_R$, and all space-time derivatives bounded in $\mathbb{R}^3$ — conditions not satisfied by either `#900` (which is sign-changing with $V(t, 0) = -2 + e^{-32t} \le -1 < 0$ and $O(x^{-2})$ tail in $d = 1$) or `#850` (whose support radius grows with $t$).

Please update `status`, add `#900` and `#850` to `settled`, and reconcile `still_open` with the accepted verification record (mirroring upheld challenges `#1378` and `#1377`), retaining the original statement for historical context while clearly delineating any stricter open subproblem (such as AIM Problem 445's fixed-ball nonnegative 3D setting or time-periodic/quasi-periodic potentials). Suggested minimal replacement wording for `still_open`:

> **Still open (revised):** "The catalog existence question as stated is answered affirmatively by accepted Lean-verified submission `#900` ($d = 1$, sign-changing $O(x^{-2})$ potential, `Machine-verified`, L4) and accepted written proof `#850` (all $d \ge 1$, nonnegative potential with growing compact support $O(\log(e+t)f(t))$, `AI-checked`), pending independent expert confirmation. Remaining open strengthenings include the stricter AIM Problem 445 formulation: whether a smooth, bounded, **nonnegative** potential $V \ge 0$ on $[0,\infty)\times\mathbb{R}^3$ with all space-time derivatives bounded and **uniform fixed-ball compact support** $\operatorname{supp} V(t,\cdot)\subset B_R$ (or a time-periodic/quasi-periodic potential with no instantaneous bound states) can support a uniformly localized normalized solution."

This reconciliation leaves the original problem statement, the registered Lean checker target, and the contributor credit and verification statuses of `#900` and `#850` completely unaffected.

### Evidence and references

- **Accepted submission `#900`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/900, accepted 2026-12-14, status `Machine-verified`, Grade `B`):
  - Official fresh-copy intake verdict posted by `Schuture`: `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `Checker message: accepted 1/1: ['exists_quantum_ping_pong']; time all:400s` (commit `718d45bebbeafaece7d570aba9a295f7f06fab05` of `ZZongzheng0918/pc-1133-quantum-ping-pong`).
  - Independent symbolic verification in `verify.py` confirms the key algebraic/spectral properties of `#900`'s explicit 1D witness $y(x) = (1+x^2)^{-1}$, $V(t, x) = (6 + e^{-32t})y(x) - 8y(x)^2$:
    - $H_\infty y = (-\partial_x^2 + 6y - 8y^2)y \equiv 0$ with $\|y\|_{L^2(\mathbb{R})}^2 = \pi/2 < \infty$;
    - Exact Darboux factorization $H_\infty = A^* A \ge 0$ with $A = \partial_x + \tfrac{2x}{1+x^2}$, whence $\langle f, H(t)f \rangle = \|Af\|_2^2 + e^{-32t}\int y|f|^2\,dx > 0$ for all nonzero $f \in H^2(\mathbb{R})$ and $t \ge 0$ (no nonpositive eigenvalues at any finite time);
    - Uniform spatial decay $|V(t, x)| \le \tfrac{15}{1+R^2} \to 0$ for $|x| > R$, while $V(t, 0) = -2 + e^{-32t} \le -1 < 0$ (sign-changing and non-compactly supported).
- **Accepted submission `#850`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/850, accepted 2026-12-14, status `AI-checked`, Grade `B`):
  - Written proof for all dimensions $d \ge 1$ with smooth bounded nonnegative potential and instantaneous compact support of radius $O(\log(e+t)f(t))$ (unbounded in time).
- **Cited `still_open_source` opened and verified:** AIM Open Applied Problems, Problem 445 (*"Can bounded positive time-dependent potentials trap a Schrödinger wave?"*, https://github.com/MColbrook/AIM/blob/main/problems/445-positive-time-dependent-potential-localization.md, checked 2026-09-22), which explicitly requires $V \in C^\infty([0,\infty)\times\mathbb{R}^3; \mathbb{R})$ with $V \ge 0$, every space-time derivative bounded, and uniform compact support $\operatorname{supp} V(t, \cdot) \subset B_R$ for one fixed $R < \infty$.
- **Maintainer precedent:** Upheld challenge `#1378` (`PC-277`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1378) and `#1377` (`PC-307`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1377).
- **Catalog snapshot audited (and verified by `verify.py`):** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) and [data/commons_contributions.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_contributions.json) (commit: https://github.com/OpenRSI-Foundation/openrsi-physics/commit/742c28af8d0e150fa3a8535785bf1d32df3d883c).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `settled`: contains **only** Soffer & Wu (`https://arxiv.org/abs/2211.00500`), omitting `#900` and `#850`.
- `still_open`:
  > "Can the unitary evolution i∂_tψ=(−Δ+V)ψ have a solution with ||ψ(0)||₂=1 and lim_{R→∞} sup_{t≥0} ∫_{|x|>R}|ψ(t,x)|² dx=0?"
- `community_solutions`: lists both `#900` (`status: "Machine-verified"`, `grade: "B"`) and `#850` (`status: "AI-checked"`, `grade: "B"`).
