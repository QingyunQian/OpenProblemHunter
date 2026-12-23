# PC-003066 — Additional Invariant Sectors Forced by Exact Scar Towers

Complete, self-contained resolution of all three parts of Physics Commons problem **PC-003066** (*Additional invariant sectors forced by exact scar towers*).

## Main Results
1. **Irreducibility Criterion & $`U(1)`$ Shiraishi–Mori Sufficiency (Theorems 1–2):**
   - **Theorem 1 (Local-Marginal Shadow Duality):** Within an occupied symmetry sector $`\mathcal{H}_{L,\alpha}`$, a subspace $`W = \mathrm{im}(Q) \subseteq \mathcal{K}_{L,\alpha}^\perp`$ is $`\mathcal{A}_r`$-invariant iff $`\Pi_{\mathcal{V}_r}(\mathcal{M}(Q)) \subseteq \Pi_{\mathcal{V}_r}(\mathcal{M}(\mathcal{T}_L))`$; fixed-$`r`$ irreducibility holds iff $`\limsup_L r_*(\mathcal{T}_L, \alpha_L) < \infty`$.
   - **Theorem 2:** Generalizes Moudgalya–Motrunich Lemma 1 to on-site $`U(1)`$ charge conservation with contiguous integer charges, proving $`\mathcal{A}_{3r_0}^{\mathrm{loc}}`$ acts irreducibly on $`\mathcal{K}_{L,Q}^\perp`$ under exact local-kernel closure and partition-complement overlap (PBC $`L \ge 3r_0`$, OBC $`L \ge 4r_0 - 1`$).
2. **Structural Conditions Forcing Additional Invariant Blocks for Every Fixed $r$ (Theorems 3–6):**
   - Four non-perturbative mechanisms surviving all Type I/II/III sum-of-range-$`r`$ cancellations: 2-patch Knill–Laflamme indistinguishability (Theorem 3), zero-creation local-factorization decoupling (Theorem 4 & QCA Corollary 4.1), growing-window classical-covering + isolated-support diagonal freezing (Theorem 5), and same-sector dilute-defect vacuum forcing for $L \ge 4r$ (Theorem 6).
3. **Exponentially Many Forced Blocks with Asymptotically Unit-Fraction Giant Block — YES (Theorems 7–8):**
   - **Theorem 7 (Classical Weak Fragmentation / Exponential Center):** Explicit range-3 nonintegrable spin-1 $`U(1)`$ Shiraishi–Mori parent Hamiltonian with both an $`O(L)`$ De Bruijn covering tower (Variant 7A) and a single translation-invariant, equally spaced, logarithmic-entanglement rung per occupied sector (Variant 7B) forcing exponentially many pairwise inequivalent invariant blocks for every fixed $r \ge 3$, while $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L,S^z}`$ is a single irreducible giant block occupying fraction $`\ge 1 - (4/9)^{\lfloor(1-|\mu|)L/8\rfloor - 1} \to 1`$ ($`1 - \sqrt{8/3}(2/3)^L`$ at $`S^z = 0`$).
   - **Theorem 8 (Purely Quantum / Non-Abelian Commutant):** Self-contained symplectic proof of pure `[[L, k(L), d(L)]]` CSS codes ($`k(L) \ge 0.2L - 2`$, $`d(L) \ge \lfloor 0.07 L \rfloor`$) embedded in $`\mathcal{H}_\pm \subset (\mathbb{C}^3)^{\otimes L}`$ forcing $`\mathcal{C}_r \supseteq M_{2^{k(L)}}(\mathbb{C})`$ for every fixed $r \ge 2$ while $`\mathcal{H}_\pm^\perp`$ is a single irreducible block of fraction $`1 - (2/3)^L \to 1`$.

## Contents
- `proof.md` — Complete self-contained proof (Sections 1–5, Theorems 1–8).
- `verify_all.py` — Standalone verification script (Python 3 + NumPy; run with `python3 -I verify_all.py`).
- `verification_output.txt` — Exact captured stdout of `python3 -I verify_all.py` (exit code 0).
- `log.md` — Research and verification log.
- `sources.md` — Directly opened and verified sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory (timestamps preserved).
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproducing Verification
```bash
python3 -I verify_all.py
```
