# PC-010557: Stability of Thermal Long-Range Entanglement in the 3D Fermionic Toric Code

## Summary of Solution

**Answer: Yes (Complete, Self-Contained Proof — Theorem 1).**

For every fixed inverse temperature $`\beta > \beta_0 := \ln 10`$ ($`T < T_0 = 1/\ln 10 \approx 0.434294`$) and every fixed perturbation interaction range $r \ge 0$, we establish an explicit $`L`$-independent local strength bound

$$
\epsilon_0(\beta, r) = \frac{e^{-2\beta M(r)}}{\beta} \min\!\left\{ 1,\; \frac{1}{2 e^4 N_{\mathrm{nb}}(r)},\; \frac{\beta - \ln 10}{4 e^4 N_{\mathrm{nb}}(r) M_{\mathrm{eff}}(r)} \right\} > 0
$$

such that for **every** Hermitian perturbation $`V = \sum_X V_X`$ of range $\le r$ and local strength $`\|V\|_{\mathrm{loc}} \le \epsilon_0(\beta, r)`$ (arbitrary non-commuting, complex-valued, breaking all microscopic stabilizer and anomalous 2-form symmetries), and every mixture $`\sigma \in \operatorname{SRE}(C_{\mathrm{SRE}}(\ln L)^p)`$ of polylogarithmic-depth short-range-entangled spin states:

$$
\frac{1}{2} \|\rho_{\beta, V} - \sigma\|_1 \ge 1 - \frac{3 L^3}{25} \frac{e^{-(\beta - \ln 10)(\ln L)^2}}{1 - e^{-(\beta - \ln 10)}} - \exp\!\left( -\epsilon' \left\lfloor \frac{L}{28(R_{\mathrm{LC}}(L) + 2)} \right\rfloor^3 \right) = 1 - O(L^{-\infty}),
$$

where $\epsilon' = 2.5 \times 10^{-15}$ and $`R_{\mathrm{LC}}(L) = r_{\mathrm{gate}} C_{\mathrm{SRE}} (\ln L)^p + O((\ln L)^2) = \operatorname{polylog}(L)`$.

### Proof Architecture (Zero Unproven Hypotheses, Zero External Black Boxes)

1. **Exact 3D fTC algebra & pure-$`B_p`$ fermion path deformability (Lemma 1)** and **elementary $`\mathbb{F}_2`$-cohomology local generation in contractible boxes (Lemma 2)**.
2. **Exact Duhamel polymer expansion in joint $`(s_A, E)`$ stabilizer eigenspaces (Lemma 3)**: exact trace factorization of small polymers even alongside arbitrary large wrapping components, Möbius-inversion reality, and an explicit 4-line boundary-capping extension to all non-boundary closed dual 1-cycles $`E \in \mathcal{E}_{\mathrm{cl}}`$.
3. **Self-contained 4-line finite-deletion induction & uniform-in-$`s_A`$ Peierls bound (Lemma 4 & Theorem 2)**: proves $`\Pr_{\rho_{\beta, V}}[\exists \gamma : |\gamma| \ge \lceil (\ln L)^2 \rceil] \le 4 Q_L(\lceil (\ln L)^2 \rceil) = O(L^{-\infty})`$ uniformly over proliferating vertex syndromes $`s_A \in \mathcal{S}_A`$.
4. **Strictly nearest-neighbor polylogarithmic-depth 8-layer shifted block cleaner (Lemma 5)**: handles arbitrary $L \ge 2w$ (no divisibility assumption), compiled to depth $`O((\ln L)^6)`$ and spatial light-cone radius $`O((\ln L)^2)`$, obeying the exact non-diagonal Kraus bound $`\Tr[P_\varnothing \mathcal{C}(\rho)] \ge \Tr[P_{\mathrm{good}} \rho]`$ for arbitrary $\rho$.
5. **Self-contained dimension-free 3D fermionic anomaly overlap bound (Lemma 6)** + ancilla depolarization and trace-distance data processing (Section 7).

## Files

- `proof.md` — Complete self-contained mathematical proof (Theorems 1–2, Lemmas 1–6).
- `verify_all.py` — Standalone Python/NumPy/SciPy verification script (8 independent verification suites covering 3D fTC algebra, $`\mathbb{F}_2`$ local generation, non-boundary loop extension, Duhamel ED factorization/reality & signed polymer deletion, 8-layer block cleaner on $L = 68, 75, 83$, 3D anomaly patch geometry & constants, quantitative $`\epsilon_0(\beta, r)`$ threshold audit, and 10-qubit perturbed Gibbs-state ED Kraus witness).
- `verification_output.txt` — Exact output from running `python3 -I -W error verify_all.py`.
- `sources.md` — Verified bibliography of all directly opened sources.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 integrity checksums for all tracked files.

## Reproduction

```bash
python3 -I -W error verify_all.py
sha256sum -c SHA256SUMS
```
