# PC-011362: Shifted-Base Formula for Positive Equivariant Symplectic Homology of Prequantizations

- **Problem ID:** `PC-011362` (short ID `PC-11362`)
- **Field:** Mathematical Physics / Symplectic Topology
- **Result:** **YES** — Complete rigorous proof for both the filling version **(F)** and the symplectization version **(NF)**, including bases with $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$, $\Delta'\le n$, and all free homotopy classes.
- **Contributor:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) (`https://github.com/QingyunQian`)

## Main Result

Let $(B,\omega)$ be a closed connected symplectic manifold of real dimension $2n$ with integral $[\omega]$ and $c_1(TB)=\lambda[\omega]$ in $H^2(B;\mathbb{R})$ ($\lambda>0$), and let $\pi:M\to B$ be its prequantization circle bundle. Under either the filling hypotheses **(F)** (strong filling $W$ with $c_1(TW)=0$ and zero map $H_1(M;\mathbb{Q})\to H_1(W;\mathbb{Q})$) or the symplectization hypotheses **(NF)** ($c_1(\xi)=0$, $H_1(M;\mathbb{Q})=0$, minimal Chern number $N_B>1$, index-admissible contact form with contractible Reeb orbits having $\mu_{\mathrm{CZ}}>3-n$), we prove that $\lambda\in\mathbb{Z}_{\ge 1}$, $\Delta'=2\lambda\in 2\mathbb{Z}_{\ge 1}$, and for every integer $k\in\mathbb{Z}$,
$$
HC_k(M) \cong \bigoplus_{m\ge 1} H_{k - m\Delta' + n}(B;\Lambda),
$$
including all free homotopy classes in $W$ (under **(F)**) and in $M$ (under **(NF)**), with no lacunarity ($H_{\mathrm{odd}}(B;\mathbb{Q})=0$) or large-index ($\Delta'>n$) restriction.

## Proof Overview

1. **Topological setup (Lemma 1):** Integral Gysin exact sequences force $\lambda\in\mathbb{Z}_{\ge 1}$, $[F]=0\in H_1(M;\mathbb{Q})$, $\Delta'=2\lambda\in 2\mathbb{Z}_{\ge 1}$, goodness of all perturbed fiber orbits, positive Chern numbers on all non-constant holomorphic spheres in $B$, and semipositivity of $W$.
2. **Degree stabilization (Lemma 2):** Positivity $\Delta'\ge 2$ stabilizes $HC_k(M)$ for all $k\le k_0$ at finite slope $M_0$ and finite Borel approximation $S^{2N+1}$.
3. **Universal pearl-chain index bound (Lemma 3):** For a residual $\omega$-compatible $J_B$ on $B$ and fixed Morse–Smale pair $(g, g_B)$, reducing any limit pearl-bubble chain in $B$ to pairwise distinct simple spheres and applying evaluation transversality yields $2\langle c_1(TB), A\rangle + M(p) - M(q) \ge 2$ whenever $A\neq 0$ (and $\ge 0$ when $A=0$).
4. **Master Index Inequality via SFT neck-stretching (Theorem 4):** Stretching the neck with fixed $(\widehat{\Omega}, H_0)$ and degenerating the Borel perturbation toward $(H_0, J_0)$ forces, below any energy cutoff $E$: $\varphi_j\equiv 0$ for all $j\ge 2$; $\varphi_1$ purely local and diagonal ($\pm m T^{\alpha_{p,m}}\widehat{p}_m$); and $\varphi_0$ strictly lower-triangular with $\widecheck{C}\to\widehat{C}$ component $\Delta$ decreasing $(m, M(p))$ with valuation strictly exceeding $\alpha_{\max}$.
5. **Explicit chain homotopy and valuation-ring truncation (Lemma 5 & Theorem 1):** Uniform $\varepsilon_0$-interleaving bounds all finite bars of $C^{(\nu)}_*$ by $L_1 + 2\varepsilon_0$. Over $R_E=\Lambda_0/(T^E\Lambda_0)$ ($E=2\eta$), $(d_X)^2=0$ automatically forces $Q=M^{-1}\Delta$ to commute with $d_{\widecheck{}}$, giving an explicit $R_E$-linear chain homotopy $d_X h' + h' d_X = T^{\alpha_{\max}}(\mathrm{id}-\Phi\circ\Pi)$ from the shifted base Morse complex and matching the exact rank of $T^\eta\cdot H_{k_0}(X_*)$ to $\sum_{m\ge 1} b_{k_0-m\Delta'+n}(B)$.

## Contents

- `proof.md` — Complete self-contained mathematical proof.
- `verify_all.py` — Pure Python standard library verification suite (5 suites: exhaustive Master Index Inequality, exact rational Borel chain homotopy equivalence on non-lacunary models with $d_B\neq 0$, exact truncated Novikov ring $\mathbb{Q}[T]/(T^E)$ homotopy and Smith Normal Form bar counts, independent cross-checks across 3 geometric families, and Abreu–Macarini $r_M$ periodicity checks).
- `verification_output.txt` — Verbatim output of `verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted research trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files.

## Reproducing the Verification

```bash
python3 verify_all.py
```
