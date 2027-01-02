# PC-14211: Redundancy Scaling in a Partly Mixed Environment at Large System Entropy

**Full solution** characterizing the exact necessary and sufficient conditions on the dephasing unitaries $\{U_{k,s}\}$, pointer distribution $\{p_s\}$, and bath spectrum $\rho_{E_k}(0)$ for the mixed-bath redundancy scaling law $R_\delta(h)/R_\delta(0) \to 1 - h/\ln(d_E)$ as $H(S) \to \infty$.

## Summary of Main Results

This solution resolves **PC-14211** in full generality—covering both arbitrary deterministic interactions (without randomness, pairwise-independence, finite-type, or $\ln D = O(H)$ assumptions) and the general heterogeneous/continuous-type pairwise-independent rate class, under both the small-$\delta$ / capacity-saturating pure calibration (Calibration I) and the literal fixed-$\delta$ unit-prefactor calibration (Calibration II):

1. **Model-Free Exact Theory (Theorems 1–3)**:
   - Establishes the exact pure-dephasing identity $I(S:F;\rho) = \sum_{k\in F}(\ln d_E - h_k) - D(\bar{\tau}_F(\rho)\|\pi^{\otimes |F|}) + \mathcal{D}(S:F;\rho)$, the universal clipped upper bound $\chi(S:F;\rho) \le L_H(\sum_{k\in F}(\ln d_E - h_k)) + e^{-1}$, universal concavity of $m \mapsto \mathbb{E}_{F_m}[\chi(S:F_m;\rho)]$, and dimension-free decoherence control under uniform integrability of normalized surprisal $X_H = (-\ln p_S)/H$ (allowing $D = \infty$).
   - Under Calibration I, pure calibration is equivalent to **$L^1$-AEP** ($\mathbb{E}[|X_H - 1|] \to 0$) plus pure fragment isotropy below capacity; given this, $\lim_{\delta\to 0^+}\limsup R_\delta(h)/R_\delta(0) \le 1 - (h + \liminf \bar{D}_1(\rho_h))/\ln d_E \le 1 - h/\ln d_E$, with equality **if and only if** both **(M1)** asymptotic single-site mixed-state isotropy $\bar{D}_1(\rho_h) \to 0$ and **(M2)** vanishing intra-fragment total correlation $\frac{1}{m}\mathcal{I}_{\text{tot}}(\bar{\tau}_{F_m}(\rho_h)) \xrightarrow{P} 0$ for all $x = m/H \in (0, \frac{1}{\ln d_E - h})$.
   - Under Calibration II (fixed $\delta \in (0,1)$), proves the sharp universal ceiling $\limsup R_\delta(h)/R_\delta(0) \le \frac{1}{1-\delta}(1 - (h+\bar{D}_1(\rho_h))/\ln d_E)$ and exact two-sided relative-entropy deficit conditions.

2. **General Heterogeneous / Continuous-Type Rate Theory & Spectral Classification (Theorems 4–5)**:
   - Removes the finite-type, identical-$\rho_k$, and $\ln D = O(H)$ assumptions of prior submission `#7045` via an explicit universal decoherence exponent bound $1 - \kappa_k \ge \frac{1}{2}(\chi_k/(\ln d_E + 2))^4$, commuting regularized references $\tilde{\sigma}_k = (1-\varepsilon)\sigma_k + \varepsilon \pi$, and the universal surprisal variance bound $\operatorname{Var}(-\ln\lambda) \le 4 d_E / e^2$.
   - Proves a complete qubit ($d_E = 2$) dichotomy via a self-contained proof of scalar Mrs. Gerber's Lemma: in the heterogeneous pairwise-independent qubit class, $R_\delta(h)/R_\delta(0) \le 1 - h/\ln 2$ with equality iff a $1-o(1)$ fraction of sites are either pure-balanced or pure-invariant.
   - Completely classifies **random diagonal-phase unitaries** (physical commuting dephasing Hamiltonians): universal mixed scaling holds **if and only if** the bath eigenbasis $\{|e_i\rangle\}$ and interaction eigenbasis $\{|\phi_a\rangle\}$ are **mutually unbiased bases** (complex Hadamard overlap $|W_{ai}|^2 = 1/d_E$). Also classifies shift-type unitaries, showing **subspace-spreading super-linearity** ($r(\rho_h)/r(\rho_0) = 1/2 > 1 - \ln 2/\ln 3$) for non-uniform $\mathbb{Z}_3$ shifts.

3. **Sharp Counterexamples & Extreme Phenomena (Theorems 6–7 & Proposition 8)**:
   - **Deterministic $d_E = 2$ hierarchical qubit counterexample (Theorem 6)**: Refutes the minimality of $d_E = 3$ outside the pairwise-independent class. Every site has exact balance $\bar{\tau}_k(\rho_0) = \bar{\tau}_k(\rho_h) = I/2$, exact zero discord $\mathcal{D}(S:F_m) \equiv 0$, and exact pure capacity saturation $\min(x, 1)$, yet exhibits a sharp phase transition in $\delta$ and limiting ratio $\lim_{\delta\to 0^+} R_\delta(h)/R_\delta(0) = \frac{h_2(\gamma*q)-h_2(q)}{h_2(\gamma)} < 1 - h/\ln 2$, approaching $0$ as the sparsity parameter $b \to \infty$.
   - **Mixedness-enhanced Quantum Darwinism in $d_E \ge 3$ (Theorem 7)**: Under fixed-$\delta$ Calibration II, dark-subspace waking yields $R_\delta(h)/R_\delta(0) > 1 - h/\ln d_E$ and even **$R_\delta(h) > R_\delta(0)$** whenever $h < \delta\ln(d_E - 1)$, alongside explicit constructions of zero-redundancy collapse ($R_\delta(h) = 0$) and cross-type cancellation.
   - **Infinite-dimensional ($D = \infty$) and heavy-tailed pointers (Proposition 8)**: Geometric pointers satisfy $L^1$-AEP and Theorem 4, whereas super-exponential heavy tails ($\ln D_H = H\ln H$) break even the pure calibration under an ideal Haar-random bath.

## Contents

- `proof.md` — Complete, self-contained mathematical proof of Theorems 1–7, Propositions 3.3 & 8, and all lemmas.
- `verify_all.py` — Standalone Python 3 verification script (requiring `numpy` and `scipy`) checking every analytic identity, bound, canonical model, and counterexample (including exact finite-size enumeration and $D = 65{,}536$ exact-posterior simulations).
- `verification_output.txt` — Verbatim stdout from executing `verify_all.py`, ending with `ALL CHECKS PASSED`.
- `log.md` — Chronological research and verification log.

## Reproduction

```bash
python3 verify_all.py
```
