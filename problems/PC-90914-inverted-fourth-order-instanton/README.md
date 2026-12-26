# PC-90914: Fourth-Order Nonadiabatic Instanton Rate Theory in the Marcus Inverted Regime

## Verdict

**SOLVED (Full rigorous reformulation & asymptotic convergence proof for general multidimensional anharmonic and non-Condon systems in the Marcus inverted regime, $\tau_{\mathrm{p}} < 0$).**

For smooth $f$-dimensional anharmonic diabatic potentials $V_{\mathrm{A}}(\mathbf{q}), V_{\mathrm{B}}(\mathbf{q})$ and smooth real-valued non-Condon diabatic couplings $\Delta(\mathbf{q})$ (with $\Delta(\mathbf{q}^\ddagger) \neq 0$) under continuum conditions **(i)** (bound reactant + Ohmic bath with bounded support or Gaussian cutoff, making $Q(z)$ entire) or **(ii)** (open continuous-spectrum channels), at fixed $\beta\hbar > 0$ and fixed $\tau_{\mathrm{p}} < 0$ (isolated non-degenerate instanton saddles), we derive the exact inverted-regime semiclassical rate components $k_{4A}^{\mathrm{sc}} = -\tilde{k}_{4A}^{\mathrm{sc}}/Z_{\mathrm{A},0}^{\mathrm{sc}} < 0$ and $k_{4B}^{\mathrm{sc}} = (\tilde{k}_{4B,\tau\tau}^{\mathrm{sc}} + \tilde{k}_{4B,\mathrm{clos}}^{\mathrm{sc}})/Z_{\mathrm{A},0}^{\mathrm{sc}} < 0$ (with $\tilde{k}_{4B,\mathrm{clos}}^{\mathrm{sc}} \equiv 0$ in case **(ii)**) and prove separate convergence of both relative errors to zero:
$$\lim_{\substack{\hbar \to 0 \\ \beta\hbar,\,\tau_{\mathrm{p}} < 0\text{ fixed}}} \frac{\left|k_{4A}^{\mathrm{sc}} - k_{4A}^{\mathrm{qm}}\right|}{\left|k_{4A}^{\mathrm{qm}}\right|} = 0 \quad [\mathcal{O}(\hbar)], \qquad \lim_{\substack{\hbar \to 0 \\ \beta\hbar,\,\tau_{\mathrm{p}} < 0\text{ fixed}}} \frac{\left|k_{4B}^{\mathrm{sc}} - k_{4B}^{\mathrm{qm}}\right|}{\left|k_{4B}^{\mathrm{qm}}\right|} = 0 \quad \left[\mathcal{O}\!\left(\frac{\hbar}{\ln(1/\hbar)}\right)\right].$$

## Key Theoretical Advances (`proof.md`)

1. **Exact Cauchy Contour Deformation & Closing-Segment Theorem (Proposition 1, Theorem 1, Lemmas 1–2):**
   - Proves $\tau$-invariance and exact commutation of $\operatorname{Re} z \to 2\tau_{\mathrm{p}}(\beta/2) < 0$ with the disconnected linear subtraction $k_2^2 T_0 + k_2 k_{\mathrm{b}} T_1$ in $\tilde{k}_{4A}^{\mathrm{reg}}$.
   - Retains the closing segments at $z_0 = iT_0$ and $z_1 = iT_1$ in $\tilde{k}_{4B}^{\mathrm{reg}}$, proving an exact non-vanishing $\mathcal{O}(k_2/\hbar)$ closing-segment contribution $I_{\mathrm{closing}}$ in case **(i)** (identically zero in case **(ii)** and 1D linear diabats) that improves case **(i)** convergence from slow $\mathcal{O}(1/\ln(1/\hbar))$ to sharp $\mathcal{O}(\hbar/\ln(1/\hbar))$.
   - Proves exact annihilation of the $\mathcal{O}(k_2/\hbar)$ real parts of $I_{\tau t}$ and $I_{t\tau}$ at $\tau_0^* = \tau_{\mathrm{r}}/2, \tau_1^* = \tau_{\mathrm{p}}/2$ via real-time turning-point Newtonian trajectory symmetry (Lemma 1), and the universal action hierarchy $0 < S_2(\beta) < S_{4A}(\beta) = 2S_2(\beta/2) < 2S_2(\beta) < 2S_2(\beta) + \beta\hbar|\Delta G|$ (Lemma 2).
2. **Exact Morse Indices, Lefschetz Thimbles, and Maslov Phase Cancellation (Theorem 2):**
   - Establishes exact dimension-independent phase cancellation $+1$ in all nuclear dimensions $f \ge 1$ for $k_2^{\mathrm{sc}}$, $k_{4A}^{\mathrm{sc}}$, and $k_{4B}^{\mathrm{sc}}$, with exact Morse indices: $\mathbf{H}_{\mathrm{RP}}^{(2)}$ ($N_{\mathrm{B}} f + 1$), $\mathbf{\Sigma}_2$ ($f+1$), $\mathbf{\Theta}_+$ ($f$, strictly negative-definite), $\mathbf{\Theta}_-$ ($0$, strictly positive-definite), $\mathbf{\Sigma}_{4A}$ ($2f+3$), $\mathbf{H}_{\mathrm{RP}}^{(4A)}$ ($2N_{\mathrm{B}} f + 3$), $\mathbf{\Phi}_0$ ($f+1$), and $\mathbf{\Phi}_1$ ($2f+1$), and proves $d_0 > 0, d_1 > 0$ globally in the inverted regime.
3. **Exact Sign Reversal of $k_{4B}$ and Non-Condon Corner-Plus-Edge Asymptotics (Theorems 3–4, Lemma 4.1):**
   - Along both inverted half-instantons, $V_{\mathrm{A}}(\mathbf{q}) > V_{\mathrm{B}}(\mathbf{q})$, so $\alpha_1(\tau_0) < 0$ pairs with $\tau_1 < 0$ and $\alpha_0(\tau_1) > 0$ pairs with $\tau_0 > 0$; the negative orientation $\tau_1^* < 0$ reverses the sign of both diagonal-split integrals, giving $\tilde{k}_{4B,\tau\tau}^{\mathrm{sc}} < 0$.
   - Proves the exact two-term $\mathcal{O}(\hbar\ln(1/\hbar)) + \mathcal{O}(\hbar)$ corner-plus-edge expansion with path-dependent non-Condon weights $\Delta[\mathbf{q}_{\mathrm{r}}(\tau_0)]^2$ and $\Delta[\mathbf{q}_{\mathrm{p}}(\tau_1)]^2$.

## Verification Summary (`verify_all.py`, `verification_output.txt`)

- **Check 1 (1D Crossed Linear Diabats, $\tau_{\mathrm{p}} < 0$):** Exact exponent factorization (`5.00e-16`), exact 2D $\mathcal{A}_{\tau\tau}$ vs inverted Dawson formula (`1.11e-15`), exact matrix vs closed-form $k_{4A}$ (`3.33e-16`), and uniform `< 2.8%` Taylor bound (`2.702%` peak, `7.08e-5` at $\tilde{\beta}=17.62$).
- **Check 2 (Continuum Gaussian-Ohmic Spin-Boson, Case (i)):** Direct-vs-deformed Cauchy identity with closing segments verified to `1.89e-11`; $k_{4A}^{\mathrm{Gauss}}$ rel. err drops to `8.25e-4` (`1.29e-2` uniform) and $k_{4B}^{\mathrm{sc}}$ rel. err drops from `29.0%` to `2.88%` across $\hbar \in [0.1, 0.0125]$.
- **Check 3 (Anharmonic + Strongly Non-Condon Open-Channel Scattering, Case (ii)):** Exact continuum Numerov + banded $\operatorname{Re}\hat{G}_J^+$ ODE (Wronskian-checked to `< 3.1e-5`); across $\hbar \in [0.1, 0.00625]$, $k_{4A}^{\mathrm{unif}}$ rel. err drops to `0.65%` (`4.44%` Gaussian) and $k_{4B}^{\mathrm{sc}}$ rel. err drops to `-3.27%` (vs `+7.72%` for naive Condon approximation).
- **Check 4 (Multidimensional $f = 1, 2, 3$ Coupled Anharmonic Ring-Polymer Audit):** Verifies all Morse indices, $(-1)^f/(-1)^f = +1$ sign cancellations, $\mathbf{\Theta}_+ < 0, \mathbf{\Theta}_- > 0, d_0 > 0, d_1 > 0$, and van Vleck vs full 4-bounce RP prefactor equivalence to `< 6.5e-14`.

## Files

- `proof.md` — Complete mathematical derivation and proofs (Proposition 1, Lemmas 1–2, Lemma 4.1, Theorems 1–4).
- `verify_all.py` — Self-contained verification script covering all 4 benchmarks (~33 s on CPU).
- `verification_output.txt` — Verbatim stdout from `python3 verify_all.py`.
- `log.md` — Research, derivation, and numerical debugging log.
- `trace/session_trajectory_redacted.jsonl` — Redacted timestamped research trajectory.
- `SHA256SUMS` — SHA-256 manifest verified via `shasum -a 256 -c SHA256SUMS`.

## Reproduction

```bash
python3 verify_all.py
```
Requires only standard Python 3 with `numpy` and `scipy`.
