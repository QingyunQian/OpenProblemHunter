# PC-013560: Single-round entropy certification from planted cubic IQP circuits

**Problem:** [PC-013560](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13560) (`quantum_information`, Founding Catalog)  
**Result:** Complete conditional resolution and sharp characterization (Theorems 1–5)

## Summary of Results

1. **Universal $\Theta(\sqrt{n})$-Dimensional Independent Subspace & Exact Polynomial-Space $o(2^n)$-Time Gap/XEB Evaluator (Theorem 1):** Every cubic Boolean polynomial $f \in \mathbb{F}_2[x_1, \dots, x_n]$ deterministically admits an independent subspace of dimension $r(n) = \lfloor (1 + \sqrt{8n - 7})/2 \rfloor > \sqrt{2n} - 1/2$ constructible in $O(n^4)$ time and $O(n^3)$ space. Combined with shared alternating symplectic congruence over $\mathbb{F}_2$, all $\ell$ exact amplitudes $a_f(s_i)$, probabilities $p_f(s_i)$, and $\hat{\chi}_f(s_1, \dots, s_\ell)$ are computed in time $O(2^{n - \sqrt{2n} + 1/2}(n^{3/2} + \ell n)) = o(2^n)$ and strictly polynomial space $O(n^3 + \ell n)$ (beating the previously claimed $O(n^2 2^n)$ polynomial-space cubic gap bound in `arXiv:2609.39918`).
2. **Exact Parameter- and Space-Preserving Classical Soundness Reduction (Theorem 2):** Under polynomial-space $\mathsf{ExpPlantedIndSp}$, every randomized polynomial-space classical prover $\mathcal{A}$ running in time $o(2^{\kappa n})$ satisfies $|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)| = \mathrm{negl}(n)$ with zero parameter or space loss, proving pass probability strictly bounded away from $1$ under single-round $\mathsf{ExpXEB}(\mathcal{P}_3(n))$ or multi-circuit $\mathsf{ExpXEB}_{b',\ell}(\mathcal{P}_3(n))$ ($b' \in (0, 1)$), together with a sharpness proof for the $b = 1 \to b' < 1$ threshold shift.
3. **Exact Single-Round Second-Moment Concentration & Honest Completeness (Theorem 3):** Exact algebraic identity for $Z_f = 2^n \sum_x p_f(x)^2$ and closed-form $\mathrm{Var}_{\mathcal{P}_3(n,h)}[Z_f] \le 30 \cdot 2^{-n}$ ($\alpha < 1/2$), proving honest single-round XEB pass probability $1 - O(\ell^{-1/2})$.
4. **Quantum Single-Round Entropy Certification — Sharp Dichotomy (Theorems 4 & 5):**
   - **Obstruction (Theorem 4):** Under *only* polynomial-time (or arbitrary $2^{o(n)}$-time) quantum indistinguishability alongside $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ and $o(2^n)$-time classical indistinguishability, no prover-black-box reduction can prove $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} = \Omega(n)$ (adaptive entropy-collapse barrier) or even $H > 0$ under poly-time quantum indistinguishability (zero-entropy XEB-transfer barrier).
   - **Tight Positive Theorem (Theorem 5):** Upgrading quantum indistinguishability to $O(2^{n/2}\mathrm{poly}(n))$-time (polynomial-space) distinguishers removes both barriers via BHMT Quantum Amplitude Estimation, duplicate-safe random-index Aaronson–Hung min-entropy certification on $\mathcal{P}_3(n)$, and an $O(2^{B/2}\mathrm{poly}(n))$-time sequential collision-pair distinguisher, establishing $\Pr[H_2(\mathcal{Q}(f)) > B/2 - 3\log_2 n] \ge 1 - 2\varepsilon - o(1)$ and $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} \ge \frac{B}{2}(1 - 2\varepsilon - o(1)) = \Omega(n)$.

## Files

- `proof.md` — Full self-contained mathematical proofs of Lemmas 1–2 and Theorems 1–5.
- `verify_all.py` — Independent numerical and algebraic verification suite (deterministic seed).
- `verification_output.txt` — Exact output from running `python3 verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted discovery and verification trajectory.
- `SHA256SUMS` — SHA-256 checksums for all files in this directory.

## Reproducing the Verification

```bash
python3 verify_all.py
```

Requires Python 3.10+ and NumPy.
