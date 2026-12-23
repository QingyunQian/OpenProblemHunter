# PC-014073: Conditional Nonlinear Stability of Nonresonant Quenches in Strong Long-Range Ising Chains

**Partial result (conditional two-level framework):** establishes conditional long-time stability results for nonresonant quenches in strong long-range Ising chains under explicit nonresonance hypotheses (not proved to hold on an open/positive-measure set of initial orientations), with Level 2 restricted to $`0 < \alpha < 5/8`$ (conditional on semiclassical rotor–magnon hypotheses `(L2-A1)–(L2-A4)`).

## Main Results

1. **Exact Kac Spectrum & Global LMG Kolmogorov Nondegeneracy (`proof.md` §2)**:
   - **Lemma 2.1**: Explicit Abel-summation decay bound $`|f_\ell^{(L)}(\alpha)| \le C_\alpha |\ell|^{-(1-\alpha)}`$ uniformly in $L \ge 4$, exact sum rule $`\sum_{\ell\neq 0} f_\ell^{(L)}(\alpha) = -1`$, strict contraction $`|f_\ell^{(L)}(\alpha)| < 1`$, and exact $\ell^2$ scaling $`S_2(L,\alpha) \asymp 1`$ ($`0<\alpha<1/2`$), $\log L$ ($`\alpha=1/2`$), $L^{2\alpha-1}$ ($`1/2<\alpha<1`$).
   - **Theorem 2.2**: Closed-form Gauss–AGM formula for the classical LMG orbital period $`T_{\mathrm{cl}}(E)`$, proving strict global Kolmogorov nondegeneracy $`\Omega_0'(I_0) < 0`$ everywhere in the ferromagnetic well and $`\Omega_0'(I_0) > 0`$ everywhere in the paramagnetic region (zero twistless points away from the separatrix $`E_{\mathrm{cr}} = -h`$).
2. **Level 1 — Self-Consistent Spin-Wave Equations for All $`0 < \alpha < 1`$ (`proof.md` §3)**:
   - **Theorem L1.1**: Exact symplectic Dirac–Frenkel TDVP formulation (S-SCSW) in global real-analytic Darboux coordinates $`(\phi, Z; \{x_\ell, y_\ell\})`$ with $`Z = (1-\epsilon)\cos\theta`$, identifying the exact $`O(\epsilon^2)`$ symplecticity/energy violation in the truncated SCSW equations of Defenu–Lerose–Pappalardi (2024).
   - **Theorem L1.2 & Theorem L1.3**: Global $`SO^+(2,1)`$ Floquet–Bogoliubov reduction and KAM characterization (uniform-in-$`L`$ periodic orbits persist; fixed-$`L`$ semiclassical KAM tori persist for $`\mu \ll \mu_*(L)`$; standard uniform-in-$`L`$ full-dimensional KAM proofs at $s=1/2$ are blocked by UV frequency accumulation at $2\bar\omega$ with spacing $`\ell^{-(2-\alpha)} \to 0`$ and algebraic action decay $`\tilde n_\ell(0) \asymp \ell^{-2(1-\alpha)}`$, without proving absence of tori).
   - **Lemma 3.1 & Theorem L1.4**: Logarithmic-harmonic compactness lemma proving a $`\ge \tilde c_r (\log L)^{-\tau}`$ lower bound on all non-conserving even and odd combinations up to $`|m| \le C_0 r \log L`$ under strengthened hypothesis $`(\mathrm{NR}_r^{\mathrm{ext}})`$, yielding conditional arbitrary-order Birkhoff stability $`\epsilon(t) \le C_r \eta_L(\alpha)`$ and $`|\tilde I_0(t) - \tilde I_0(0)| \le C_r \eta_L(\alpha)^2`$ for $`|t| \le T_r^{(1)}(L) = c_r (\log L)^{-c_r'} \eta_L(\alpha)^{-r}`$ (surpassing $`T_{\mathrm{sw}} \sim L^{1-\alpha}`$ at all $`0<\alpha<1`$), contrasted with $`T_{\mathrm{Ehr}} \sim (2\Lambda_{\mathrm{KS}})^{-1}\log L`$ blowup when $`\Lambda_{\mathrm{KS}} > 0`$.
3. **Level 2 — Exact Many-Spin Dynamics on $`(\mathbb{C}^2)^{\otimes L}`$ (`proof.md` §4)**:
   - **Theorem L2.1**: Exact $`SU(2)`$ Wigner–Eckart selection rules ($`\Delta\delta_S \in \{0,\pm 1,\pm 2\}`$) via closed-form highest-weight Clebsch–Gordan coefficients and exact operator-norm bounds on 3-magnon and 4-magnon interactions on $`\mathcal{H}_{\le\Delta}`$.
   - **Theorem L2.2**: Exact $`k`$-independent collective Heisenberg closure $`e^{i\hat H_0 t}\tilde S_k^\mu e^{-i\hat H_0 t} = \sum_\nu \hat M_{\mu\nu}(\hat{\mathbf{S}};t)\tilde S_k^\nu`$ and spectrally filtered UV quasi-conserved depletion operator sharpening the UV rate from $`O(K^{-(1-\alpha)})`$ to $`O(\gamma^{-1} K^{-2(1-\alpha)})`$ for all $`0<\alpha<1`$.
   - **Theorem L2.3 & §4.4**: Conditional on $`(\mathrm{NR}_r^{\mathrm{ext}})`$ (single-magnon/odd-divisor extension `(L2-A0)`) and semiclassical rotor–magnon Assumptions `(L2-A1)–(L2-A4)`, proves arbitrary-order exact many-spin state fidelity and bounded spin depletion $`\langle\hat\delta_S(t)\rangle \le C_0 S_2(L,\alpha)`$ for $`|t| \le T_r^{(2)}(L) = c_r L^{r\beta_\alpha}(\log L)^{-c_r} \gg T_{\mathrm{sw}}`$ across $`0 < \alpha < 5/8`$ ($`\beta_\alpha = 1/2`$ for $\alpha\le 1/2$, $\frac{5}{2} - 4\alpha$ for $`1/2<\alpha<5/8`$), plus diagnosis of the $`\alpha \in [5/8, 1)`$ global-norm / Anderson-orthogonality barrier and finite-$`L`$ accidental resonances.

## Package Contents

- [`proof.md`](proof.md): Conditional two-level proofs (Lemma 2.1, Theorem 2.2, Theorems L1.1–L1.4, Lemma 3.1, Theorems L2.1–L2.3 conditional on `(L2-A0)–(L2-A4)`, §4.4) and numerical summary.
- [`verify_all.py`](verify_all.py): Standalone Python/NumPy/SciPy verification script (6 test suites including exact Kac spectrum, AGM twist, Floquet monodromy & compactness gaps, Level-1 S-SCSW vs truncated DLP, Wigner–Eckart CG & exact $`k`$-independent closure, and exact symmetry-reduced many-spin ED up to $`L=16, T=10^4, T=\infty`$).
- [`verification_output.txt`](verification_output.txt): Exact unedited output of `python3 -I -W error verify_all.py` (all 6 suites PASS, exit code 0).
- [`log.md`](log.md): Research, debugging, and mathematical audit log.
- [`sources.md`](sources.md): Directly opened and verified primary and supporting references.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver session trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_all.py
```
