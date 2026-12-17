# [Challenge] PC-1542: Recorded general-graph Glauber mixing bound stops at 1.809Δ, omitting arXiv:2611.04699's (1 + 1/e + γ)Δ ≈ 1.368Δ theorem

### Problem

PC-1542

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The `settled` record for **PC-1542** (*Rapid mixing of Glauber dynamics at q >= Delta + 2 and strong spatial mixing threshold for proper graph colorings*, `status = "open"`, `checked = "2026-11-30"`) lists `arXiv:2407.04870` as the strongest general bounded-degree mixing result:
> "Improves optimal O(n log n) mixing of flip and single-site Glauber dynamics on arbitrary bounded-degree graphs to q >= 1.809 Delta for Delta >= 125."

However, the entry's own `sources` list already contains **Xiongxin Yang (`arXiv:2611.04699v1`, submitted 3 November 2026 — predating `checked = "2026-11-30"`)**, titled *"Glauber Dynamics for Sampling Colorings: Rapid Mixing above $(1+1/\mathrm{e})\Delta$ via Hidden Hard-Core Models"*, tagged **only** as `role = "restated as open"` and **completely omitted from `settled`**.

In **Theorem 1** of `arXiv:2611.04699v1`, Yang proves that for every $\gamma > 0$ there exist $\Delta_0(\gamma) < \infty$ and $\kappa_\gamma > 0$ such that for **every** $n$-vertex graph $G$ of maximum degree at most $\Delta \ge \Delta_0(\gamma)$ and every
$$q \ge \left(1 + \frac{1}{\mathrm{e}} + \gamma\right)\Delta \qquad \left(1 + \frac{1}{\mathrm{e}} \approx 1.367879\right),$$
the single-site heat-bath Glauber dynamics $P$ for uniform proper $q$-colorings of $G$ has spectral gap at least $\kappa_\gamma / n$ and worst-start total-variation mixing time
$$t_{\mathrm{mix}}(P, \varepsilon) \le \frac{n}{\kappa_\gamma}\left(n\log q + \log\frac{1}{\varepsilon}\right),$$
which is polynomial in $n$ with constants depending only on $\gamma$ (uniformly in $\Delta, q, n$). This directly addresses the dynamical sub-question of PC-1542 (`checker_scope`: polynomial worst-start total-variation mixing of heat-bath Glauber dynamics on all finite simple graphs of maximum degree at most $\Delta$) and reduces the general-graph threshold by **$0.4411\Delta$** below the recorded $1.809\Delta$ bound (passing below Vigoda's $11/6\Delta$, Chen–Delcourt–Moitra–Perarnau–Postle's $1.809\Delta$, and even the local-sparsity $\alpha_0\Delta \approx 1.7632\Delta$ barrier). Section 2 of `arXiv:2611.04699v1` also notes concurrent Bochner-inequality progress, including Li and Oveis Gharan's $\Omega_\alpha(1/n)$ spectral gap for list colorings above $\alpha^*\Delta \approx 1.7408\Delta$ on general graphs.

**Minimal suggested replacement wording**

- Re-tag `https://arxiv.org/abs/2611.04699` in `sources` with role `"progress"` (or add a `"progress"` entry alongside `"restated as open"`), noting its preprint status.
- Add an entry to `settled` recording `arXiv:2611.04699v1`, Theorem 1:
  > "Yang (November 2026 preprint, `arXiv:2611.04699`, Theorem 1) proves an $\Omega_\gamma(1/n)$ spectral gap and $O_\gamma(n^2 \log q)$ worst-start total-variation mixing time for single-site heat-bath Glauber dynamics on arbitrary $n$-vertex graphs of maximum degree at most $\Delta \ge \Delta_0(\gamma)$ whenever $q \ge (1 + 1/\mathrm{e} + \gamma)\Delta \approx 1.368\Delta$ (with $O(n\log n)$ optimal mixing still recorded at $q \ge 1.809\Delta$ in `arXiv:2407.04870`)."
- Keep `status` calibrated to the remaining open range $\Delta + 2 \le q < (1 + 1/\mathrm{e})\Delta$ (and small $\Delta < \Delta_0(\gamma)$) as well as the equilibrium strong spatial mixing threshold $q_*(\Delta)$.

**Unaffected scope**

The full $q \ge \Delta + 2$ polynomial-mixing conjecture (`checker_scope`), optimal $O(n \log n)$ mixing below $1.809\Delta$, the equilibrium strong spatial mixing threshold $q_*(\Delta)$, and accepted community solution [#611](https://github.com/OpenRSI-Foundation/physics-commons/issues/611) on subdivided graphs remain unaffected.

### Evidence and references

- **Primary source (opened HTML `https://arxiv.org/html/2611.04699v1`):** Xiongxin Yang, *"Glauber Dynamics for Sampling Colorings: Rapid Mixing above $(1+1/\mathrm{e})\Delta$ via Hidden Hard-Core Models"*, `arXiv:2611.04699v1` [cs.DS], submitted 3 November 2026 (`https://arxiv.org/abs/2611.04699`).
  - **Theorem 1:** *"For every $\gamma > 0$, there exist $\Delta_0(\gamma) < \infty$ and $\kappa_\gamma > 0$ such that for every $n$-vertex graph $G$ of maximum degree at most $\Delta \ge \Delta_0(\gamma)$ and every $q \ge (1 + 1/\mathrm{e} + \gamma)\Delta$, the Glauber dynamics $P$ for proper $q$-colorings of $G$ has spectral gap at least $\kappa_\gamma/n$, and hence satisfies, for every $\varepsilon \in (0, 1)$, $t_{\mathrm{mix}}(P, \varepsilon) \le \frac{n}{\kappa_\gamma}(n\log q + \log \frac{1}{\varepsilon})$."*
  - **Section 2 (*Comparison with concurrent works*):** Notes Chen & Liu ($q \ge (1+\delta)\Delta$ for girth $\ge 5$), Haqi ($q \ge \Delta + 5$ on line graphs), and Li & Oveis Gharan ($q > \alpha^*\Delta$, $\alpha^* \approx 1.7408$, for general-graph list colorings).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 1542`, `PC-001542`).
- **Standalone verification:** `verify.py` (passes with exit code 0; confirms exact snapshot fields showing `arXiv:2611.04699` tagged only `"restated as open"` and omitted from `settled`, and verifies the exact constant hierarchy $1 + 1/\mathrm{e} \approx 1.367879 < 1.7408 < \alpha_0 \approx 1.763223 < 1.809 < 11/6 < 2$).

#### Verbatim catalog excerpt (`PC-001542`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-11-30"`
- `sources` entry: `{"title": "Glauber Dynamics for Sampling Colorings: Rapid Mixing above $(1+1/\\mathrm{e})Δ$ via Hidden Hard-Core Models", "year": 2026, "url": "https://arxiv.org/abs/2611.04699", "role": "restated as open"}`
- `settled`: lists only [#611](https://github.com/OpenRSI-Foundation/physics-commons/issues/611) and `https://arxiv.org/abs/2407.04870` (*"Improves optimal O(n log n) mixing of flip and single-site Glauber dynamics on arbitrary bounded-degree graphs to q >= 1.809 Delta for Delta >= 125."*).

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
