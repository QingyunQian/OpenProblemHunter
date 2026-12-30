# PC-014569 · Moore–Read order for hard-core bosons with Kapit–Mueller hopping at filling one

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-014569) · **Complete affirmative solution with flux-density and interaction-class classification**

We answer the open question of **PC-014569** in the **affirmative**—with a sharp characterization of both the stabilizing interaction regime and the failure modes of competing interaction classes and high flux densities. For hard-core bosons ($n_i \in \{0, 1\}$, $U = \infty$) with the full unprojected Kapit–Mueller hopping at filling $\nu = N/N_\Phi = 1$, a broad, gapped **non-Abelian Moore–Read (Pfaffian) topological phase** is stabilized at low-to-moderate flux densities ($\phi \le 1/5$, topologically certified at both $\phi = 1/6$ and $\phi = 1/5$) by **moderately attractive nearest-neighbour coupling ($V_1 < 0$) combined with repulsive next-nearest and third-neighbour couplings ($V_2 > 0, V_3 > 0$)**. By contrast, pure hard-core bosons ($V = 0$), purely repulsive short-range or dipolar interactions, and high flux densities ($\phi \ge 1/3$, tested up to $N = 8$ at $\phi = 1/3, 1/2$) fail to maintain an isolated Moore–Read ground-state manifold, instead succumbing to level crossings, interband collapse, commensurate charge-density-wave (CDW) crystals, or compressible states.

## Key Findings

1. **Exact Analytic Mechanism (Feshbach Screening, Induced Three-Body Shift, and Dimer-Pairing + Exclusion):**
   - **Theorem 1 (Hard-Core Feshbach Screening & Trace Identity for $\Delta w_3^{\mathrm{eff}}$):** Exact Feshbach projection of $H_{\mathrm{KM}}^{(2)} + U \hat{D}$ onto the two-body lowest Landau level (LLL) maps bare $U = \infty$ to a finite, flux-dependent effective pseudopotential $\bar{v}_0^{\mathrm{eff}}(\phi)/\Delta_{\mathrm{band}}(\phi)$ rising monotonically from $0.2243$ at $\phi = 1/6$ to $0.3775$ at $\phi = 1/2$, while leaving all $m \ge 2$ Laughlin pairs exact zero modes ($\bar{v}_2^{\mathrm{eff}} = 0$). Using the exact bosonic symmetric-space trace identity $\overline{E}_3^{\mathrm{LLL}}(V_{2\mathrm{b}}) \equiv 3\,\overline{E}_2^{\mathrm{LLL}}(V_{2\mathrm{b}})$, the basis-independent excess $\Delta w_3^{\mathrm{eff}} = \overline{E}_3^{\mathrm{LLL}} - 3\overline{E}_2^{\mathrm{LLL}}$ measures the band-mixing-induced effective three-body interaction directly.
   - Pure hard-core bosons ($V = 0$) suffer from both $\bar{v}_2^{\mathrm{eff}} = 0$ and an **attractive** induced three-body shift $\Delta w_3^{\mathrm{eff}} = -0.00246 < 0$, causing the $(2,2)$ level crossing observed by Ji and Zhang (`arXiv:2609.25585`) at $U/\Delta_{\mathrm{band}} \simeq 1.65$.
   - Purely repulsive dipolar interactions ($V_{\mathrm{dip}} = 6.0$ at $\phi = 1/6$) raise $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}}$ only by pushing $\bar{v}_0^{\mathrm{eff}} = 0.730 > \Delta_{\mathrm{band}} = 0.611$, collapsing the two-body interband gap, crushing LLL weight to $w_{\mathrm{LLL}} = 0.084$, driving an opposite-parity level crossing ($\mathcal{O}_{\mathrm{MR}}(0,0) = 0.000000$), and turning $\Delta w_3^{\mathrm{eff}} = -0.00622 < 0$.
   - Combining **attractive $V_1 < 0$ with repulsive $(V_2, V_3) > 0$** simultaneously (i) lowers $\bar{v}_0^{\mathrm{eff}}$ to keep the two-body LLL bandwidth safely inside $\Delta_{\mathrm{band}}$, (ii) tunes $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} \approx 0.30\text{–}0.39$, (iii) flips the band-mixing-induced three-body shift strongly **repulsive** ($\Delta w_3^{\mathrm{eff}} = +0.01413$ at $(-0.80, 1.00, 1.00)$ and $+0.02008$ at $(-0.85, 1.05, 1.05)$) via hard-core $r = 1$ dimer pairing plus $V_2, V_3$ three-particle exclusion, and (iv) prevents 1D chain/stripe formation via $V_1 + V_3 > 0$.

2. **Exact Non-Abelian Topological Theorem (Theorem 2):**
   - For any even symmetric nondegenerate integer $K$-matrix of arbitrary rank $r$ with odd $|\det K|$, reduction modulo $2$ shows $\operatorname{adj}(K) \equiv \bar{K}^{-1} \pmod 2$ is alternating, so every diagonal entry of $\operatorname{adj}(K)$ is even and $(\det K)\sigma_{xy} = \mathbf{t}^T \operatorname{adj}(K)\mathbf{t} \in 2\mathbb{Z}$. Consequently, $\sigma_{xy} = \pm 1$ is mathematically impossible for **any** Abelian bosonic topological order of odd degeneracy $d$ (including $d = 3$) and also impossible for any 3-fold CDW stacked with an invertible bosonic integer quantum Hall state ($|\det K| = 1 \implies \sigma_{xy} \in 2\mathbb{Z}$). Any gapped bosonic phase on the torus with $d = 3$ and $C_{\mathrm{tot}} = +3$ ($\sigma_{xy} = +1$) is therefore strictly **non-Abelian**.

3. **Five-Diagnostic Topological Certification Across Two Flux Densities ($\phi = 1/6$ and $\phi = 1/5$):**
   - **$\phi = 1/6$ ($6 \times 6$, $N = 6$, full 36-sector spectrum):** Across an open region $V_1 \in [-1.00, -0.55]$, $V_2 = V_3 \in [0.60, 1.25]$, the exact Moore–Read momentum sectors $\{(0,0), (3,0), (0,3)\}$ form a sharply isolated gapped triplet ($r = \delta_3/\Delta_3 = 0.2405$ at $(-0.80, 1.00, 1.00)$ and $r = 0.0319$ at $(-0.80, 1.20, 1.20)$—sharper than projected on-site repulsion $r = 0.453$). At $(-0.80, 1.00, 1.00)$:
     - **Spectral flow ($\theta_x \in [0, 1]$):** Strictly non-closing gap $\Delta_{\min}(\theta_x) = 0.0364 > 0$ with exact flux periodicity.
     - **Many-body Chern number:** $C(0,0) = +1.000000$, $C(3,0) = C(0,3) = +1.000000 \implies C_{\mathrm{tot}} = +3.000000$ ($\sigma_{xy} = +1.000000$).
     - **Liquid structure factor:** $\max_{\mathbf{q} \neq 0} S(\mathbf{q}) = 1.325$ (no CDW order).
     - **Exact LLL projection & Particle Entanglement Spectrum (PES):** Average LLL weight $w_{\mathrm{LLL}} = 0.453$ ($\mathcal{O}_{\mathrm{MR}}^{\mathrm{raw}} = 0.422$, quantitatively reconciling the modest raw overlaps $< 0.3\text{–}0.4$ of Kapit, Ginsparg, and Mueller `arXiv:1109.4561` with virtual interband dressing), **conditional LLL overlap $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.930$**, exact LLL-projected $N_A = 3$ PES count $38$ with gap $\Delta\xi_{38} = 3.257$, and full unprojected $N_A = 2$ PES count $21$ with exact sector distribution $(4,3,4,3,4,3)$ and gap $\Delta\xi_{21} = 0.560$.
     - **Exact zero-gap-closing adiabatic continuity path ($n_{\max} = 2$):** Interpolating continuously from the exact zero-energy unprojected Moore–Read parent state ($U = 0, V = 0, \Delta_3 = 0.0121$) through intermediate $(U, V_1, V_2, V_3)$ to hard-core $U = \infty$ $(-0.80, 1.00, 1.00)$ keeps the Moore–Read triplet strictly isolated everywhere with $\Delta_3 \ge 0.0121$ (expanding to $0.0451$ at $U = 25$ and $0.0420$ at $U = \infty$).
   - **$\phi = 1/5$ ($5 \times 6$, $N = 6$):** At $(-0.60, 0.90, 0.60)$, the exact Moore–Read sectors $\{(0,0), (0,0), (0,3)\}$ form a featureless liquid ($\max S(\mathbf{q}) = 1.161$) with exact quantized Chern number $C(0,0)_{d=2} = +2.000000, C(0,3)_{d=1} = +1.000000 \implies C_{\mathrm{tot}} = +3.000000$, LLL weight $w_{\mathrm{LLL}} = 0.532$, conditional Moore–Read overlap $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.925$, and exact $N_A = 3$ PES count $38$ with $\Delta\xi_{38} = 2.969$.

4. **High-Flux Breakdown & Competing-Phase Diagnostics ($\phi = 1/3, 1/2$):**
   - At $N = 8, \phi = 1/3$ ($6 \times 4$), $(-0.80, 1.20, 0.60)$ exhibits a deceptive three-fold degeneracy in the exact Moore–Read sector $(0,0)^3$ ($r = 0.769$), which our structure-factor and Chern diagnostics expose as a **period-3 stripe CDW impostor** ($S(4,0) = 5.170$, $C_{\mathrm{tot}} = 0.000000$) stabilized by $V_1 + V_3 < 0$. Raising $V_3 > |V_1|$ melts the stripe directly into a gapless/compressible multiplet ($r > 60$). At $\phi = 1/2$ ($N = 8, 4 \times 4$ and $N = 10, 4 \times 5$), hard-core Moore–Read order is absent across all tested interactions, giving way to checkerboard/stripe CDWs or compressible liquids.

## Contents

- [proof.md](proof.md) — Complete theoretical derivations (Theorems 1–2), mechanism analysis, full multi-flux and soft-core/hard-core exact diagonalization tables, and scope discussion.
- [verify_all.py](verify_all.py) — Standalone zero-dependency verification suite (Python 3 standard library + embedded C++17/OpenMP engines covering Suites 1–7).
- [verification_output.txt](verification_output.txt) — Complete unedited output from executing `verify_all.py`.
- [log.md](log.md) — Concise chronological research and computational verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver transcript.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity checksums for all tracked files.

## Reproduction

```bash
python3 verify_all.py --threads 8
# Optional single-suite execution:
python3 verify_all.py --threads 8 --suites 1,2,3
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
