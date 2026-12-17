# [Challenge] PC-2251: Bai, Gu and Peres (arXiv:2612.09960) prove N = ∞ for d ≥ 11, leaving only 3 ≤ d ≤ 10 open

### Problem

PC-2251

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalogue entry for **PC-2251** (*One-or-infinity dichotomy for the number of trees in the minimal spanning forest on Z^d*, `status = "open"`, `checked = "2026-11-30"`) is out of date relative to Bai, Gu, and Peres (`arXiv:2612.09960v1`, submitted 6 December 2026), which already prompted the upheld challenge [#550](https://github.com/OpenRSI-Foundation/physics-commons/issues/550) on sibling entry PC-934.

Specifically, PC-2251 still states:
> "It is established that N = 1 almost surely in dimensions d = 1 and d = 2, whereas N = infinity is conjectured above a critical dimension d_c (widely expected to be 6 or 8). Prove or refute Newman's dichotomy conjecture that for every dimension d >= 1, the number N of trees in the minimal spanning forest on Z^d is almost surely either 1 or infinity, so that no finite multiplicity 2 <= N < infinity can occur."

Its `checker_scope` likewise still requests:
> "Proof of the one-or-infinity dichotomy for the minimal spanning forest on Z^d for every d >= 1"

and neither `sources` nor `settled` mentions `arXiv:2612.09960`. However, Theorem 1.1 of Bai, Gu, and Peres (`arXiv:2612.09960v1`) proves that the minimal spanning forest $F$ on the nearest-neighbor lattice $\mathbb{Z}^d$ has **infinitely many components almost surely ($N = \infty$)** for every $d \ge 11$ (and on sufficiently spread-out lattices for every $d \ge 7$), while Theorem 1.2 proves $N = \infty$ almost surely on nearest-neighbor $\mathbb{Z}^d$ for $7 \le d \le 10$ conditional on the critical Bernoulli percolation mean-field two-point bound `(MF)`. Thus Newman's one-or-infinity dichotomy is already established (with $N = \infty$) for every $d \ge 11$ unconditionally, and remains unconditionally open only for **$3 \le d \le 10$**.

Notably, in the [14 December 2026 upheld decision on #550](https://github.com/OpenRSI-Foundation/physics-commons/issues/550#issuecomment-7702002340), maintainers updated PC-934 (live on 15 December 2026 with `status = "partially_resolved"` and `checked = "2026-12-15"`) and noted *"Thank you also for flagging PC-2251 for separate review"*, yet PC-2251 itself has not yet been updated.

**Minimal suggested replacement wording**

- Update `status` from `"open"` to `"partially_resolved"`, add `https://arxiv.org/abs/2612.09960` as a `"progress"` source (noting its preprint status), and record Theorems 1.1 and 1.2 in `settled`.
- Replace the outdated background and closing sentences of `statement` with:
  > "It is established that $N = 1$ almost surely in dimensions $d = 1$ and $d = 2$, and Bai, Gu, and Peres (2026 preprint, `arXiv:2612.09960`, Theorem 1.1) prove that $N = \infty$ almost surely on nearest-neighbor $\mathbb{Z}^d$ for every $d \ge 11$ (and for $7 \le d \le 10$ conditional on the mean-field two-point bound (MF), Theorem 1.2), settling Newman's one-or-infinity dichotomy for $d \ge 11$. Prove or refute Newman's dichotomy conjecture for the remaining open dimensions $3 \le d \le 10$: that for every $d \in \{3, \dots, 10\}$, the number $N$ of trees in the minimal spanning forest on $\mathbb{Z}^d$ is almost surely either $1$ or $\infty$, so that no finite multiplicity $2 \le N < \infty$ can occur."
- Reconcile `still_open` and `checker_scope` to reflect that $d \in \{1, 2\}$ ($N = 1$) and $d \ge 11$ ($N = \infty$, preprint `arXiv:2612.09960`) are settled, leaving $3 \le d \le 10$ open (with $7 \le d \le 10$ conditional on `(MF)`).

**Unaffected scope**

The open question for nearest-neighbor dimensions $3 \le d \le 10$ (including $d = 3$, PC-660), Timar's non-amenable result (`arXiv:1506.01370`), and the already-updated sibling entry PC-934 are unaffected.

### Evidence and references

- **Primary source (opened HTML `https://arxiv.org/html/2612.09960v1`):** Tianyi Bai, Chenlin Gu, and Yuval Peres, *"The minimal spanning forest is disconnected in high dimensions"*, `arXiv:2612.09960v1` [math.PR], submitted 6 December 2026 (`https://arxiv.org/abs/2612.09960`).
  - **Theorem 1.1:** *"1. For every $d \ge 11$, on the nearest-neighbor lattice $G_d(1) = \mathbb{Z}^d$, $F$ has infinitely many components almost surely. 2. For every $d \ge 7$, there is $R_0(d) < \infty$ such that, on $G_d(R)$ for every $R \ge R_0(d)$, $F$ has infinitely many components almost surely."*
  - **Theorem 1.2 & Section 1:** Under the mean-field two-point bound `(MF)` $c(1+|x|)^{2-d} \le \tau_{p_c}(x) \le C(1+|x|)^{2-d}$, $F$ has infinitely many components a.s. for every $d > 6$ and finite range $R \ge 1$; *"For the nearest-neighbor lattice in dimensions $7 \le d \le 10$, the conclusions of Theorem 1.2 remain conditional on (MF)."*
- **Upheld precedent on sibling PC-934:** [#550](https://github.com/OpenRSI-Foundation/physics-commons/issues/550), [upheld decision (14 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/550#issuecomment-7702002340), and [live-update confirmation (15 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/550#issuecomment-7735549230).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 2251`, `PC-002251`; compared with `no = 934`, `PC-000934`, which was updated to `status = "partially_resolved"`, `checked = "2026-12-15"`).
- **Standalone verification:** `verify.py` (passes with exit code 0; confirms exact snapshot divergence between `PC-002251` and `PC-000934` and checks the Section 1 shell-summability exponents $7 - d$ vs Theorem 1.1).

#### Verbatim catalog excerpt (`PC-002251`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-11-30"`
- `statement`: *"It is established that N = 1 almost surely in dimensions d = 1 and d = 2, whereas N = infinity is conjectured above a critical dimension d_c (widely expected to be 6 or 8). Prove or refute Newman's dichotomy conjecture that for every dimension d >= 1, the number N of trees in the minimal spanning forest on Z^d is almost surely either 1 or infinity, so that no finite multiplicity 2 <= N < infinity can occur."*
- `checker_scope`: *"Proof of the one-or-infinity dichotomy for the minimal spanning forest on Z^d for every d >= 1"*
- `settled`: only 1 entry (`https://arxiv.org/abs/1506.01370`, Timar 2018); zero mention of `arXiv:2612.09960`.

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
