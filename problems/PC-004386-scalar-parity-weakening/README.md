# PC-004386: Physical Origin and Strict Three-Tier Weakening of the Six-Point Scalar-Parity Projection

Complete resolution of both questions in OpenRSI Physics Commons problem **`PC-004386`** for planar 4D $\mathcal{N}=4$ super-Yang–Mills (SYM) and 4D $\mathcal{N}=8$ supergravity (SUGRA) tree-level effective field theories.

## Summary of Results

1. **Physical Origin — Exact No-Go + Independent Positive Principles (Theorems 1A & 1B):**
   - **No-Go (Theorem 1A):** Pure 4D maximal super-Poincaré symmetry, full $\mathrm{SU}(4)_R$ / $\mathrm{SU}(8)_R$ (hence $\mathrm{SU}(4)\times\mathrm{SU}(4)$, $\mathsf{R}$/$\mathsf{R}_g$, and $S$), exact $CP$, cyclic/$S_6$-Bose symmetry, locality, and 10D proper Lorentz invariance $\mathrm{SO}^+(1,9)$ *cannot* derive the full six-point scalar equality $\mathscr{P} = 0$. Explicit pole-free local counterexamples: $\mathcal{O}_6^{\mathrm{SYM}}$ ($D^2 F^6$, momentum degree $8$) and $\mathcal{O}_6^{\mathrm{SUGRA}}$ ($D^4 R^6$, momentum degree $16$, at the exact $\mathcal{O}(s^8)$ threshold of Table 2 in `arXiv:2607.14230`).
   - **Positive Principles (Theorem 1B):** Full scalar parity $\mathscr{P} = 0$ *is* derived identically by either:
     - **(P1) $D \ge 11$ Proper Lorentz Uplift ($\mathrm{SO}^+(1,10)$ / Internal $\mathrm{SO}(7)$):** The proper rotation $R_7 = \mathrm{diag}(1,-1,-1,1,1,-1,-1) \in \mathrm{SO}(7) \subset \mathrm{SO}^+(1,10)$ ($\det = +1$) fixes $\mathbb{R}^{1,3}$ and maps all six scalar polarizations to their exact complements with $+1$ phase; equivalently, $\dim\mathrm{span}\{p_1,\dots,p_6,\epsilon_1,\dots,\epsilon_6\} \le 10 < D$ kills $\varepsilon_D$ identically (sharp threshold $D = 11$ vs. $D = 10$ where $\det R_6' = -1$).
     - **(P2) 10D Bosonic $\mathrm{O}(1,9)$ Parity (Tree-Level String Correlators) & KLT Double Copy:** Forbidding $\varepsilon_{10}$ in 10D bosonic tree amplitudes yields $\mathscr{P} = 0$, and the 6-point KLT double copy preserves scalar parity ($\mathscr{P}_L = \mathscr{P}_R = 0 \implies \mathscr{P}_g = 0$).

2. **Strict Three-Tier Weakening Hierarchy Implying the Exact Same Master Equations (Theorems 2A, 2B, 3A, 3B, 4):**
   - **Tier W1 ($\mathscr{P}|_{\mathcal{C}} = 0$, codimension 5):** Strictly weaker than full scalar parity even *inside* the $\mathrm{SU}(4)_R$/$\mathrm{SU}(8)_R$, $CP$-even class; admits Witness 1 ($\mathcal{O}_6^{\mathrm{SYM}}, \mathcal{O}_6^{\mathrm{SUGRA}}$) and rescues $\mathrm{SU}(8)$-invariant $\mathcal{N}=8$ SUGRA amplitudes with $g_0 \neq 0$ and $w_{4,1} = -\frac{6}{5}\kappa^2 g_0$ (`arXiv:2607.14230` Sec. 4.4) while still forcing the exact same 4-point master equations.
   - **Tier W2 ($\mathscr{P}^{(-)}|_{\mathcal{C}} = 0$, 4D-parity-odd projection only):** Because every finite pole term on $\mathcal{C}$ is strictly 4D-parity-odd and $\mathscr{P}(CP(\mathcal{A})) = -P_{4D}(\mathscr{P}(\mathcal{A}))$, restricting to $\mathscr{P}^{(-)}|_{\mathcal{C}} = 0$ leaves the entire $CP$-odd sector unconstrained (Witness 2: $\mathcal{W}_-^{\mathrm{SYM}}, \mathcal{W}_-^{\mathrm{SUGRA}}$) and uses only a rank-1 Ward functional (kernel dim $15/16$ in SYM, $255/256$ in SUGRA).
   - **Tier W3 (Codimension-6 / 2-Dimensional All-Orders Reduction):**
     - **SUGRA:** The single 1st-order forward-pair jet $\left.\partial_{x_3}\right|_{x_3=0} (\mathscr{P}_g^{(-)}/\epsilon)|_{\mathcal{C}} = 0$ on $\mathcal{C}_0 = \{p_6 = p_3 = -p_5\}$ yields $(x_2\partial_2 - x_1\partial_1)\Delta = 0$, proving $B^g = \exp[H(s)+H(t)+H(-s-t)]$ and the full 3-variable master equation (92) to all orders.
     - **SYM:** The codimension-6 union $\mathcal{S}_1 \cup \mathcal{S}_2 \cup \mathcal{C}_0^{(1)}$ yields the exact perfect-square ODE $\bigl(s^2 D'' - 2(D-1)(D-sD')\bigr)^2 / \bigl(32 s^2 (D-sD')\bigr) = 0$, proving $D(s) = \pi\alpha' s \cot(\pi\alpha' s)$, the full exponential (47)/(67), and the full 3-variable master equation (45) to all orders.
     - **Witness 3:** $E_{14}(s_{ij})\mathcal{W}_+^{\mathrm{SYM}}$ and $E_4(s_{\mathbf{T}})^2\mathcal{W}_+^{\mathrm{SUGRA}}$ strictly separate W2 from W3.

## Contents

- [`proof.md`](./proof.md) — Complete, self-contained mathematical proof of Theorems 1A, 1B, 2A, 2B, 3A, 3B, and 4.
- [`verify_all.py`](./verify_all.py) — Standalone pure-Python-3-stdlib exact verifier (6 stages, 100% exact $\mathbb{F}_P$ and $\mathbb{Q}$ arithmetic).
- [`verification_output.txt`](./verification_output.txt) — Verbatim verification log (`ALL 6 STAGES PASSED (0 failures)`).
- [`log.md`](./log.md) — Research and verification summary log.
- [`trace/session_trajectory_redacted.jsonl`](./trace/session_trajectory_redacted.jsonl) — Privacy-redacted AI session trajectory.

## Reproduce Verification

```bash
python3 -IS verify_all.py
```

Requires only the Python 3 standard library (`fractions`, `itertools`, `math`, `random`, `time`) and completes in `< 1 s`.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
