# PC-003704: Large-Energy Continuation of Strong-Coupling 2PRR Scalar Amplitudes

Complete analytical and high-precision numerical resolution of Physics Commons problem **PC-003704** (posed in `https://arxiv.org/abs/2601.22145`).

## Summary of Results

1. **Cutoff-independent continuation above $44\pi$ — YES:**
   The smooth, regular-threshold branch of the full once-subtracted 2PRR integral equations (with double discontinuity $\rho(s,t) = \rho_{\mathrm{el}}(s,t) + \rho_{\mathrm{el}}(t,s)$) continues cleanly above $44\pi$ up to
   $$c_0^{\max} = (53.2599 \pm 0.0008)\pi \qquad \left(\frac{c_0^{\max}}{32\pi} = 1.66437 \pm 0.00003\right),$$
   with $c_2(c_0^{\max}) = 2.59839 \pm 0.00008$ and $\max_s \eta_0^{\mathrm{2PRR}}(s) = 0.40475 \pm 0.00008$. For all $c_0 \in (44\pi, c_0^{\max})$, $\operatorname{Re} f_0(s)$ stays positive, obeys the asymptotically free 1-loop RG law $\operatorname{Re} f_0(s) \sim \frac{2\pi}{3\ln s} \to 0^+$, and is invariant to $6\text{--}8$ significant digits across UV cutoffs $\Lambda \in [10^8, 10^{20}]$ as well as in a cutoff-free infinite-interval analytic RG-tail formulation.
2. **Must $f_0(s) \to 0$ as $s \to \infty$? — YES (Theorem 1):**
   Using an exact symmetrized kernel cancellation ($p(u) + u^{-2}p(1/u) \equiv 1/u$), the Legendre-$Q$ addition theorem, and Heine's partial-wave sum identity with dominated convergence, we prove without any positivity assumption on $\rho_{\mathrm{el}}(s,t)$ (which is genuinely indefinite at strong coupling) that every cutoff-independent solution in the regular fixed-angle scaling class satisfies $\lim_{s\to\infty} f_0(s) = 0$ and $\lim_{s\to\infty} S_J(s) = 1$ for all even $J \ge 0$.
3. **Branch termination and largest allowed $c_0$ (Theorem 2):**
   Unlike the zero-double-discontinuity benchmark (Model 0, `https://arxiv.org/abs/2412.09610`), which hits a saddle-node fold (Point B) at $c_0^{\max,(0)} = 75.9155\pi$ with $\sigma_{\min}(J_S) \to 0$, the full 2PRR branch terminates at $c_0^{\max} = (53.2599 \pm 0.0008)\pi$ while the IR Jacobian remains strictly non-singular ($\sigma_{\min}(J_S) = 0.05355 > 0$). At $c_0^{\max}$, the exact full-model dispersive sum rule saturates $c_0$ in the IR alone ($S_{\mathrm{single}}/\pi = 105.06$, $S_{\mathrm{double}}/\pi = 51.80$), driving the UV coupling $r_*(c_0)$ transversally through zero with universal slope $\kappa = 0.013938 \pm 0.000002$. For $c_0 > c_0^{\max}$, $r_*(c_0) < 0$ enters the repulsive RG flow and hits a finite-energy UV Landau pole $s_{\mathrm{LP}}(c_0) \sim s_*\exp\big(\frac{2\pi}{3\kappa(c_0-c_0^{\max})/\pi}\big)$, restricting finite-cutoff sign-flipping solutions to $c_0^{\mathrm{cut}}(\Lambda) = c_0^{\max} + \frac{K\pi}{\ln(\Lambda/s_*)+2\pi/3} + O(\ln^{-2}\Lambda)$ with $K = \frac{2\pi}{3\kappa} = 150.26 \pm 0.02$.

## Files

- `proof.md` — Complete analytical proofs (Theorems 1 & 2, Model 0 benchmark, exact $f_0(s)$ projection, continuum tables, and quantitative explanation of the $44\pi$–$56\pi$ regime in `arXiv:2601.22145`).
- `verify_all.py` — Self-contained Python + embedded zero-dependency C++17 verification suite (6 independent suites covering exact analytical identities, Model 0, full 2PRR hard-cutoff & infinite-interval RG-tail continuation, 5-level grid refinement, supercritical Landau-pole scaling, crossing, unitarity for $J = 0, 2, 4, 6, 8, 10$, Jacobian non-singularity, and Heine sum checks).
- `verification_output.txt` — Complete archived stdout of `python3 verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproducibility

```bash
python3 verify_all.py           # Full verification suite (Python 3 stdlib + g++/clang++ only)
python3 verify_all.py --quick   # Fast smoke test (~25 s)
```
