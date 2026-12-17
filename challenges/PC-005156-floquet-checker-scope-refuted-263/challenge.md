# [Challenge] PC-5156: Registered Lean checker_scope asserts the refuted affirmative sublinear threshold while status and still_open contradict accepted solution #263

### Problem

PC-5156

### Challenge type

Checker or verification specification is wrong

### Description

In catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `PC-005156` (*Sublinear frequency scaling for a quasi-local exact Floquet logarithm*) is listed as `status: "open"`, `community_status: null`, `verification: "lean"`, `checker: "checker for a scoped milestone"`, with a **one-sided affirmative** `checker_scope`:

> *"Existence of a uniformly bounded support-size-weighted exact Hermitian logarithm at a sublinear frequency threshold for all drives in the stated class."*

This registered `checker_scope` asserts a **mathematically false proposition**, and `PC-005156`'s `status: "open"` and `still_open` directly contradict the accepted Grade A full solution `#263` already recorded as item #1 of `PC-005156`'s own `settled` list:

1. **Complete refutation of the affirmative sublinear threshold (sharp linear threshold $\omega = J N / \pi$):** Accepted `Community-reviewed` Grade A submission `#263` (6 Dec 2026, independently confirmed correct in community review `#1298` and accepted by Lean 4.35.0 `lake comparator` on the negative target `sublinear_frequency_obstruction`) proved that for every fixed body bound $k \ge 2$, every $N \ge 2$, and every drive parameter $x = N J T > \pi$, there exist smooth nearest-neighbor qubit drives within the stated per-site budget $\sup_{i,t} \sum_{X \ni i} \|h_X(t)\| \le J$ whose exact one-period propagator $U(T)$ forces **every** exact Hermitian logarithm $K$ ($e^{-iTK} = U(T)$) across all integer branch lifts to satisfy
   $$\mathcal{L}_0(K) := \inf_{K = \sum_X K_X} \max_i \sum_{X \ni i} \|K_X\| \ge \frac{\pi - b_{\max}}{T}, \qquad b_{\max} < \frac{3\pi}{2N}.$$
   Specifically, setting $\varepsilon = 2^{-N}\min\{1, (x-\pi)/\pi\}$ and $b_i = \pi(1 + \varepsilon 2^{i-1}) / (N + \varepsilon(2^N - 1))$ gives $\sum_{i=1}^N b_i = \pi$, $b_{\max} < \min(x/N, 3\pi/(2N))$, and distinct subset sums for all $S \subseteq \{1,\dots,N\}$. For the resonant cat-state unitary $U_\delta = e^{-i\delta R} e^{-i\sum_i b_i Z_i}$ ($R = |0^N\rangle\langle 1^N| + |1^N\rangle\langle 0^N|$), all $2^N - 2$ proper basis states $|S\rangle$ have distinct simple eigenphases $\theta_S = \pi - 2\sum_{i\in S} b_i \in (-\pi, \pi)$, while $|0^N\rangle$ and $|1^N\rangle$ split into $|\pm\rangle = (|0^N\rangle \pm |1^N\rangle)/\sqrt{2}$ with eigenphases $\pi \pm \delta$. For every Hermitian $A = TK$ with $e^{-iA} = U_\delta$:
   - If the cat-state integer branch lifts $m_+, m_-$ differ ($m_+ \ne m_-$), then $|\langle 0^N | A | 1^N \rangle| = |\pi(m_+ - m_-) + \delta| \ge \pi - \delta$; since only full-support terms ($|X| = N$) can connect $|0^N\rangle$ to $|1^N\rangle$, $\mathcal{L}_0(A) \ge \pi - \delta$.
   - If $m_+ = m_- = m$, then $\langle 0^N | A | 0^N \rangle = \langle 1^N | A | 1^N \rangle = (2m + 1)\pi$; along any monotone single-spin-flip path $\emptyset = S_0 \subset S_1 \subset \dots \subset S_N = [N]$, the bare phase decreases by $2\pi$ while the diagonal entry returns to its start, forcing at least one single-site flip $S_{r-1} \to S_r = S_{r-1} \cup \{j\}$ to jump in integer lift and hence satisfy $|A_{S_r,S_r} - A_{S_{r-1},S_{r-1}}| \ge 2(\pi - b_{\max})$, which gives $\sum_{X \ni j} \|A_X\| \ge \pi - b_{\max}$.

   For *any* sublinear function $f(N) = o(N)$, choosing $\omega = 1/T = J f(N)$ yields $x = N J T = N / f(N) > \pi$ for all sufficiently large $N$ and forces
   $$\frac{\mathcal{L}_\kappa(K)}{J} \ge \frac{\mathcal{L}_0(K)}{J} \ge \left(\pi - \frac{3\pi}{2N}\right) f(N) \to \infty,$$
   ruling out any uniform constant $C > 0$ (and together with `#263`'s companion upper bound for $N J T \le \pi$, establishing the sharp worst-case threshold $\omega = J N / \pi$, equivalently $\Omega = 2 N J$).

2. **Three simultaneous catalog inconsistencies:**
   - `checker_scope` describes **only** the disproved affirmative branch—a mathematically false target—even though the Lean comparator itself accepted `#263`'s negative theorem `sublinear_frequency_obstruction`.
   - `status` remains `"open"` and `community_status` remains `null`, despite `#263` being an accepted, `Community-reviewed`, Grade A **full solution** (`settled[0]`).
   - `still_open` repeats the truncated original statement asking the already-settled sublinear-threshold question.

#### Minimal replacement / fix

1. Update `PC-005156`'s `status` from `"open"` to `"resolved"` (or `"solved by community"` / `"settled"` per catalog convention) and set `community_status` to reflect the accepted Grade A `Community-reviewed` full solution `#263`.
2. Update `checker_scope` so it reflects both branches of the disjunction (or explicitly records the accepted negative Lean target `sublinear_frequency_obstruction` rather than asserting the disproved affirmative existence statement).
3. Update `still_open` to state that the posed uniform sublinear frequency-threshold question is resolved negatively (sharp threshold $\omega = J N / \pi$, $\Omega = 2 N J$, `#263`), noting that any follow-up questions (such as typical/generic heating rates or restricted subclasses of drives with smaller instantaneous spectral diameter) are outside the original worst-case formulation.

#### Unaffected scope

Accepted Grade A solution `#263`, community review `#1298`, the original statement wording (which explicitly allowed either a positive result or a negative obstruction), and the cited literature (`arXiv:1508.05797`, `arXiv:2210.13444`, `arXiv:2410.07029`, `arXiv:2607.16515`) remain valid and should be preserved intact.

### Evidence and references

1. **Self-contained first-principles verification (`verify.py`):** Explicitly constructs $U_\delta = e^{-i\delta R} e^{-i\sum_i b_i Z_i}$ by full $2^N \times 2^N$ matrix exponentiation for $N \in \{2, 3, 4, 5\}$ at $x = 1.1\pi$, verifies distinct proper eigenphases and exact cat eigenstates $|\pm\rangle$, constructs exact Hermitian logarithms $A = TK$ across representative equal-lift ($m_+ = m_-$) and unequal-lift ($m_+ \ne m_-$) branches verifying $e^{-iA} = U_\delta$ to $< 10^{-12}$, certifies $\mathcal{L}_0(A) \ge \min(\pi - \delta, \pi - b_{\max})$ on every branch, and verifies divergent $\mathcal{L}_0(K)/J \to \infty$ for $f(N) \in \{\log N, \sqrt{N}, N/\log N\}$.
2. **Accepted full solution & Lean-verified negative theorem:** Physics Commons [#263](https://github.com/OpenRSI-Foundation/physics-commons/issues/263) (`Community-reviewed`, Grade A, 6 Dec 2026; `wildfew/pc5156-floquet`, commit `6f8d0c160cb65bc40c02903edf6c07f179f66dcd`, `paper.md` §§1–4 and `check_output.txt` passing Lean 4.35.0 `lake comparator` on `sublinear_frequency_obstruction`).
3. **Independent community review confirming `#263`:** Physics Commons [#1298](https://github.com/OpenRSI-Foundation/physics-commons/issues/1298) (`Confirmed correct`, verifying both the all-branch obstruction in `paper.md` §§2–4 and the companion $N J T \le \pi$ upper bound).
4. **Foundational literature:** T. Kuwahara, T. Mori, and K. Saito, *"Floquet–Magnus Theory and Generic Transient Dynamics in Periodically Driven Many-Body Quantum Systems"*, Ann. Phys. 367, 96–124 (2016), [arXiv:1508.05797](https://arxiv.org/abs/1508.05797).
5. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` entry `PC-005156`.

### Affected submission

- https://github.com/OpenRSI-Foundation/physics-commons/issues/263 (preserved; Grade A `Community-reviewed` full solution whose Lean-verified negative theorem directly refutes the catalog's affirmative `checker_scope`)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-005156`, **status:** `open`, **community_status:** `null`, **checker:** `checker for a scoped milestone`, **verification:** `lean`
- **checker_scope:** *"Existence of a uniformly bounded support-size-weighted exact Hermitian logarithm at a sublinear frequency threshold for all drives in the stated class."*
- **settled[0]:** *"For every $N\ge2$ and $NJT>\pi$, smooth nearest-neighbor qubit drives can force every exact Hermitian Floquet logarithm to have unweighted per-site interaction norm at least $(\pi-b_{\max})/T$, with $b_{\max}<3\pi/(2N)$. This rules out a uniform sublinear threshold for every fixed body bound…"* (`https://github.com/OpenRSI-Foundation/physics-commons/issues/263`)
- **still_open:** *"On $N$ sites of fixed finite dimension, let $H(t)=\sum_{|X|\le k}h_X(t)$ have period $T$, with fixed $k$ and $\sup_{i,t}\sum_{X\ni i}\|h_X(t)\|\le J$ independent of $N$. Let $U(T)$ be its exact time-ordered one-period propagator and use $\omega=1/T$. Known bounds guarantee convergence of the Magnus…"*
