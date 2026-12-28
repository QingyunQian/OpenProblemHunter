# PC-003942 (`PC-3942`): Strong-Coupling Deconfining and Large-Splitting Limit in LWGC-Violating Heterotic Orbifolds

## Verdict

**No.** No path into the strongly coupled moduli space of the 6D $E_8 \times E_8$ heterotic $T^4/\mathbb{Z}_3$ orbifold of Reece and Rudelius Sec. 4 (`arXiv:2603.04494`) realizes $m_{\mathrm{split}}/M_6 \to \infty$, physical monopole deconfinement, or the global gauge group $G/K$ ($K \cong \mathbb{Z}_3$).

Key established theorems:
- **Exact massless chiral spectrum & $m_{\mathrm{split}} \equiv 0$:** The model has $V = 292$, $T = 1$, $H = 536$ ($H - V = 244$), including **324 strictly massless $K$-charged hypermultiplets** in $\Gamma \setminus \Gamma_{\mathrm{ext}}$ (from the $k=1,2$ twisted fixed points). Protected by 6D $\mathcal{N}=(1,0)$ chirality, they remain massless across the entire unbroken-$G$ moduli space while $m_{\mathrm{ext}}(w;\phi_6) > 0$, forcing $m_{\mathrm{split}} = 0$ identically.
- **Massless lattice generation & Dirac obstruction:** Massless hypermultiplet weights alone generate the full electric charge lattice $\Gamma$ ($[\Gamma : \mathrm{span}_{\mathbb{Z}}(\text{massless})] = 1$), and all 90 distinct $K$-charged massless weights have exact $\pm \frac{1}{3} \pmod 1$ Dirac pairings with all 90 minimal confined monopoles in $\tilde\Gamma_0 \setminus \tilde\Gamma$, breaking $K$ at $E=0$.
- **Irreducible $\mathrm{tr}\, F_{SU(6)}^4$ anomaly obstruction:** Decoupling $\Gamma \setminus \Gamma_{\mathrm{ext}}$ leaves an uncancellable irreducible quartic anomaly $\Delta B_{SU(6)} = 12 - (-6) = +18 \neq 0$ for any number of tensor multiplets $T \ge 0$.
- **Moduli-space exhaustion & finite-distance wall:** Zero gauge-singlet twisted hypermultiplets exist across all 9 fixed points, so $\mathcal{M}_{G\text{-unbroken}} = \mathcal{M}_{\mathrm{tensor}} \times \mathcal{M}_{\mathrm{hyper}}^{\mathrm{untw}}$. Exact rank-2 Green–Schwarz factorization on $\mathbb{F}_{12}$ gives $1/g_G^2 \propto e^{-\phi_6} + 6 e^{\phi_6}$ and $1/g_{E_8^{(2)}}^2 \propto e^{-\phi_6} - 6 e^{\phi_6}$, terminating $\mathcal{M}_{\mathrm{tensor}}$ at finite distance at $\phi_0 = -\frac{1}{2}\ln 6$ ($g_6 = 1/\sqrt{6}$), where exact 6D extremal black-hole integration gives $\gamma_{\mathrm{eff}}(\phi_0) = 0.7635410291\ldots > \frac{3}{4}$.
- **11D Hořava–Witten decompactification limit:** Reaching $g_{10} \to \infty$ requires $v_{T^4} \ge 6 g_{10}^2 \to \infty$. There $T_{\mathrm{flux}}/M_6^4 \sim (1 + 6 g_6^2) g_{10}^{-2/3} \to 0$ purely via decompactification while $T_{\mathrm{flux}}^{1/4}/M_{11} \sim g_{10}^{+1/6} g_6^{-1/2} \to \infty$, $m_{\mathrm{split}} = 0$, and $W$-bosons restore 10D $E_8$ rather than $G/K$.

## Files

- `proof.md`: Complete, self-contained mathematical and physical proof (Theorems 1–5).
- `verify_all.py`: Reproducible exact rational and 13-digit ODE verification script.
- `verification_output.txt`: Exact clean stdout produced by `python3 -W error verify_all.py`.
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted research session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 -W error verify_all.py
```
