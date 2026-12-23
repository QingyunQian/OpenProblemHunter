# PC-004386: Physical Origin and Strict Three-Tier Weakening of the Six-Point Scalar-Parity Projection

Complete resolution of both questions in OpenRSI Physics Commons problem **`PC-004386`** for planar 4D $\mathcal{N}=4$ super-Yang–Mills (SYM) and 4D $\mathcal{N}=8$ supergravity (SUGRA) tree-level effective field theories.

## Summary of Results

1. **Physical Origin — 4D No-Go, 10D Ward-Verified Counterexamples & Positive Principles (Theorems 1A, 1B & Proposition 1A'):**
   - **4D No-Go (Theorem 1A) & 10D $`\mathrm{SO}^+(1,9)`$ Bosonic Uplift (Proposition 1A'):** Restricted to 4D maximal super-Poincaré symmetry, full $`\mathrm{SU}(4)_R`$/$`\mathrm{SU}(8)_R`$ (hence $`\mathrm{SU}(4)\times\mathrm{SU}(4)`$, $`\mathsf{R}`$/$`\mathsf{R}_g`$, and $`S`$), exact $CP$, cyclic/$`S_6`$-Bose symmetry, little-group covariance, and locality, the little-group-exact local superamplitudes $`\mathcal{O}_6^{\mathrm{SYM}}`$ ($`D^2 F^6`$, deg $`8`$) and $`\mathcal{O}_6^{\mathrm{SUGRA}}`$ ($`D^4 R^6`$, deg $16$, at Table 2's $`\mathcal{O}(s^8)`$ threshold in `arXiv:2607.14230`) satisfy all symmetries yet violate $\mathscr{P}=0$ generically (no 10D SUSY uplift is claimed). Separately, Proposition 1A' gives explicit 10D $`\mathrm{SO}^+(1,9)`$-covariant bosonic $F^6$, $D^2 F^6$, and $D^2 R^6$ operators verified against all 6 exact 10D gauge/diffeomorphism Ward identities with $`\mathscr{P},\mathscr{P}_g \neq 0`$.
   - **Positive Principles (Theorem 1B):** Full scalar parity $\mathscr{P} = 0$ *is* derived identically by either:
     - **(P1) $D \ge 11$ Proper Lorentz Uplift ($`\mathrm{SO}^+(1,10)`$ / Internal $`\mathrm{SO}(7)`$):** The proper rotation $`R_7 = \mathrm{diag}(1,-1,-1,1,1,-1,-1) \in \mathrm{SO}(7) \subset \mathrm{SO}^+(1,10)`$ ($`\det = +1`$) fixes $\mathbb{R}^{1,3}$ and maps all six scalar polarizations to their exact complements with $+1$ phase; equivalently, $`\dim\mathrm{span}\{p_1,\dots,p_6,\epsilon_1,\dots,\epsilon_6\} \le 10 < D`$ kills $`\varepsilon_D`$ identically (sharp threshold $D = 11$ vs. $D = 10$ where $`\det R_6' = -1`$).
     - **(P2) 10D Bosonic $`\mathrm{O}(1,9)`$ Parity (Tree-Level String Correlators) & KLT Double Copy:** Forbidding $`\varepsilon_{10}`$ in 10D bosonic tree amplitudes yields $\mathscr{P} = 0$, and the 6-point KLT double copy preserves scalar parity ($`\mathscr{P}_L = \mathscr{P}_R = 0 \implies \mathscr{P}_g = 0`$).

2. **Strict Three-Tier Weakening Hierarchy Implying the Exact Same Master Equations (Theorems 2A, 2B, 3A, 3B, 4):**
   Under the problem's fixed $`\mathsf{R}`$/$`\mathsf{R}_g`$ hypothesis on the entire amplitude (including remainder $`\mathcal{R}_6`$), **W1**, **W2**, and **W3** admit the **exact same set of amplitudes**. Relaxing the pole-subtracted remainder condition in lockstep with each weaker projection (to $`\mathcal{R}_6^{(+)} \in \ker \mathscr{P}^{(-)}|_{\mathcal{C}}`$ for W2, and $`\mathscr{P}^{(-)}(\mathcal{R}_6^{(+)})/\epsilon = 0`$ on the W3 codimension-6 subloci for W3) strictly separates **$`\mathrm{Full} \supsetneq \mathrm{W1} \supsetneq \mathrm{W2} \supsetneq \mathrm{W3}`$** using **little-group-exact** (`-2` per leg in SYM, `-4` per leg in SUGRA) octahedron-face `oct1` superamplitudes:
   - **Tier W1 ($`\mathscr{P}|_{\mathcal{C}} = 0`$, codimension 5):** Strictly weaker than full scalar parity even *inside* $`\mathrm{SU}(4)_R`$/$`\mathrm{SU}(8)_R`$ ($`CP`$-even); admits Witness 1 ($`\mathcal{O}_6^{\mathrm{SYM}}, \mathcal{O}_6^{\mathrm{SUGRA}}`$) and rescues $`\mathrm{SU}(8)`$-invariant $\mathcal{N}=8$ SUGRA amplitudes with $`g_0 \neq 0`$ and $`w_{4,1} = -\frac{6}{5}\kappa^2 g_0`$ (`arXiv:2607.14230` Sec. 4.4) while still forcing the exact same 4-point master equations.
   - **Tier W2 ($`\mathscr{P}^{(-)}|_{\mathcal{C}} = 0`$, 4D-parity-odd projection only):** Because every finite pole term on $\mathcal{C}$ is strictly 4D-parity-odd and $`\mathscr{P}(CP(\mathcal{A})) = -P_{4D}(\mathscr{P}(\mathcal{A}))`$, constraining only the $`CP`$-even remainder $`\mathcal{R}_6^{(+)} \in \ker\mathscr{P}^{(-)}|_{\mathcal{C}}`$ admits little-group-exact $`CP`$-odd octahedron-face Witness 2 ($`\mathcal{W}_2^{\mathrm{SYM}}, \mathcal{W}_2^{\mathrm{SUGRA}}`$).
   - **Tier W3 (Codimension-6 / 2-Dimensional All-Orders Reduction):**
     - **SUGRA:** Under $`\mathscr{P}_g^{(-)}(\mathcal{R}_{6,g}^{(+)})/\epsilon|_{\mathcal{C}_0^{(1)}} = 0`$, the single 1st-order forward-pair jet $`\left.\partial_{x_3}\right|_{x_3=0} (\mathscr{P}_g^{(-)}/\epsilon)|_{\mathcal{C}} = 0`$ on $`\mathcal{C}_0 = \{p_6 = p_3 = -p_5\}`$ yields $`(x_2\partial_2 - x_1\partial_1)\Delta = 0`$, proving $`B^g = \exp[H(s)+H(t)+H(-s-t)]`$ and Eq. (92) to all orders.
     - **SYM:** Under $`\mathscr{P}^{(-)}(\mathcal{R}_6^{(+)})/\epsilon|_{\mathcal{S}_1\cup\mathcal{S}_2\cup\mathcal{C}_0^{(1)}} = 0`$, $`\mathcal{S}_1 \cup \mathcal{S}_2 \cup \mathcal{C}_0^{(1)}`$ yields the exact perfect-square ODE $`\bigl(s^2 D'' - 2(D-1)(D-sD')\bigr)^2 / \bigl(32 s^2 (D-sD')\bigr) = 0`$, proving $`D(s) = \pi\alpha' s \cot(\pi\alpha' s)`$, the full exponential (47)/(67), and Eq. (45) to all orders.
     - **Little-Group-Exact Witness 3:** $`E_{14}(s_{ij})\mathcal{W}_{\mathrm{oct}_1,+}^{\mathrm{SYM}}`$ and $`E_4(s_{\mathbf{T}})^2\mathcal{W}_{\epsilon,\mathrm{oct}_1,+}^{\mathrm{SUGRA}}`$ strictly separate W2 from W3.

## Contents

- [`proof.md`](./proof.md) — Complete, self-contained mathematical proof of Theorems 1A, 1B, 2A, 2B, 3A, 3B, and 4.
- [`verify_all.py`](./verify_all.py) — Standalone pure-Python-3-stdlib exact verifier (6 stages, 100% exact $`\mathbb{F}_P`$ and $\mathbb{Q}$ arithmetic).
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
