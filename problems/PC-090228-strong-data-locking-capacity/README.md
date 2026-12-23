# PC-90228 — Strong Data-Locking Capacity vs. Unassisted Quantum Capacity

Partial resolution establishing four self-contained theorems advancing **Physics Commons PC-90228** ([GitHub Issue #2373](https://github.com/OpenRSI-Foundation/physics-commons/issues/2373)), strictly complementary to earlier accepted submission [#2484](https://github.com/OpenRSI-Foundation/physics-commons/issues/2484).

## Summary of Main Results

1. **Theorem 1 (Exact $`L_S = Q`$ for All Block-PVM-Complement Channels & Unbounded $`L_S \ll L_W`$ Separation):**
   For every finite-dimensional channel whose complement has the block-projective cq form $`\mathcal{N}^c(\rho) = \sum_{x=1}^k \mathrm{Tr}(\Pi_x \rho)\,\rho_x^E`$ (encompassing all dephasing channels, generalized Schur multipliers, coherent block-dephasing channels, and Winter's MUB Hadamard family $`\mathcal{N}_{\mathrm{MUB},d}`$), we prove $`L_S(\mathcal{N}) = L_S^{(u)\infty}(\mathcal{N}) = L_S^{(u)}(\mathcal{N}) = Q(\mathcal{N}) = P(\mathcal{N})`$. On Winter's $`\mathcal{N}_{\mathrm{MUB},d}`$ this yields the unbounded separation $`L_S(\mathcal{N}_{\mathrm{MUB},d}) = 1 \ll 1 + \frac{1}{2}\log_2 d = L_W(\mathcal{N}_{\mathrm{MUB},d})`$.
2. **Theorem 2 (Universal No-Go for Pure Product-State & Bounded-Block-Entanglement Strong Locking; Resolution of Lupo–Lloyd's Key-Rate Open Question):**
   Constructing an explicit $`d(2d-1)`$-element rank-1 IC-POVM with $`\|\mathcal{M}(\Delta)\|_1 \ge \frac{1}{2d-1}\|\Delta\|_2`$ and using a coupled-state chain-rule inequality with product conditional independence and Jensen's inequality, we prove that on *every* finite-dimensional channel (including $`\mathrm{id}_d`$), any strong locking protocol using pure product codewords (or $`2^{o(n)}`$-mixtures thereof, or bounded-block-length entangled codewords) satisfies

   ```math
   R \le r_K + \phi_d\!\left(\min\!\left\{1 - \frac{1}{d},\; 2\ln 2\,(2d-1)^2\,r_K\right\}\right),
   ```

   forcing $R = 0$ for sublinear key ($`r_K = 0`$) and a mandatory linear key rate $`r_K > 0`$ for any $`R > 0`$ (settling Lupo–Lloyd 2015, Section 7).
3. **Theorem 3 (Superadditivity, EB Invariance, and Strict Failure of Guha et al.'s $`L_S^{(u)\infty}`$ on Anti-Degradable Channels):**
   We prove superadditivity and existence of $`L_S^{(u)\infty}`$, pre-/post-processing monotonicity, adaptive-measurement EB invariance $`L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = L_S^{(u)}(\mathcal{N}_1)`$, and — via Fawzi–Hayden–Sen metric uncertainty relations and the universal $1\to 2$ cloner reduction $`\mathcal{S}_2 \circ \mathcal{C} = \mathcal{D}_{d/(2(d+1))}`$ — strict positivity $`L_S^{(u)\infty} > 0 = Q`$ on $`\mathcal{E}_p`$, $`\mathcal{D}_p`$, and $`\mathcal{S}_2`$ with explicit certified finite dimensions witnessing $`L_S^{(u)} > 1 > 0 = Q`$.
4. **Theorem 4 (Exact Zero-Loss Koashi–Imoto Converse, Pointwise Support-Rank Compression, and Anti-Degradable Coincidence Obstruction):**
   For arbitrary channels and arbitrary mixed ensembles with zero Holevo loss $`I(M;B^n) = I(M;A^n)`$, Petz sufficiency and Koashi–Imoto structure imply $`I(M;B^n) - I_{\mathrm{acc}}(M;A^n) \le n Q_0(\mathcal{N}) \le n Q(\mathcal{N})`$. Under PC-90228's pointwise posterior condition, $`\mathrm{rank}(\bar\rho) \le \sum_{j=1}^{\min(M_n, \lfloor\varepsilon_n M_n\rfloor+1)} r_{(j)}`$, and on any anti-degradable channel $`\sum_{m^*}\mathrm{Tr}((D_{m^*|k^*}\otimes D_{m^*|k^*})\Lambda^{\otimes n}(\bar\rho)) \ge \frac{1-2\varepsilon_{k^*}}{K_n(\varepsilon_n + 1/M_n)}`$.

## Files

- `proof.md` — Complete self-contained proofs of Theorems 1–4.
- `verify_all.py` — Standalone zero-network verification suite (`python3 -I verify_all.py`, exit code 0).
- `verification_output.txt` — Recorded output of `python3 -I verify_all.py`.
- `log.md` — Chronological research log.
- `sources.md` — Verified primary sources opened and inspected.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Reproduction

```bash
python3 -I verify_all.py
```
