# PC-015085: Non-Vanishing of the Weizsäcker–Williams Gluon $h_{1L}^\perp$ at Subeikonal Order

## Summary of Result

**Answer:** **No** — the Weizsäcker–Williams (WW) gluon transverse-momentum distribution $h_{1L}^{\perp G\,\mathrm{WW}}(x, k_T^2)$ does **not** vanish at subeikonal order $\mathcal{O}(x^0)$ (first power suppressed in collision energy $1/s$) in full quantum QCD.

1. **Exact Full-QCD Subeikonal Operator:** Retaining exact quantum operator ordering across the final-state cut ($\bar{T}$ on the left, $T$ on the right) in the small-$x$ expansion of the WW correlator yields the previously missed $\mathsf{T}$-odd symmetric-traceless subeikonal operator:
   $$h_{1L}^{\perp G\,\mathrm{WW},[+]}(x, k_T^2)\Big|_{\mathcal{O}(x^0)} = +\frac{1}{\alpha_s\, 4\pi^4}\,\frac{(\epsilon^{li} k^j + \epsilon^{lj} k^i) k^l}{k_T^2}\,\operatorname{Im}\mathcal{W}_{01}^{ij}(\mathbf{k}),$$
   $$\mathcal{W}_{01}^{ij}(\mathbf{k}) \equiv \int d^2\boldsymbol{\xi}\, d^2\boldsymbol{\zeta}\, e^{-i\mathbf{k}\cdot(\boldsymbol{\xi}-\boldsymbol{\zeta})}\,\llangle \mathrm{tr}\!\left[\bar{T}\!\left(V_{\boldsymbol{\zeta}}\partial^i V_{\boldsymbol{\zeta}}^\dagger\right)\, T\!\left(V_{\boldsymbol{\xi}}^{j\,\mathrm{G}[2]} V_{\boldsymbol{\xi}}^\dagger\right)\right] \rrangle.$$
2. **Exact Classical Vanishing Theorem:** For *any* commuting classical background field ($\bar{T} = T$), anti-Hermiticity of $V\partial^i V^\dagger$ and $V^{j\,\mathrm{G}[2]}V^\dagger$ together with trace cyclicity forces $\operatorname{Im}\mathcal{W}_{01}^{ij}(\mathbf{k})|_{\text{cl}} \equiv 0$, explaining why classical background-field analyses (`arXiv:2504.12979`, `arXiv:2411.13431`) obtained zero.
3. **Exact Regulator-Free Pure-QCD Counterexamples at $\mathcal{O}(\alpha_s^2)$:** For unit-normalized, color-singlet, massless ($m_q = 0$, $\mu_g \to 0^+$) pure-QCD $P$-wave states—both a $q\bar{q}$ dipole and a spin-$1/2$ three-quark proton $|uud(P, S_L = \pm\frac{1}{2})\rangle$ with orbital angular momentum $L_z = S_L$—exact SymPy algebra, SU(3) color contractions, and residue calculus give the closed-form exponential integral:
   $$h_{1L}^{\perp G\,\mathrm{WW},[\pm]}(x, k_T^2) = \mp\,\frac{\kappa}{2}\,\frac{\alpha_s^2 C_A C_F}{\pi^2 k_T^2}\,E_1\!\left(\frac{k_T^2}{4\Lambda_{\mathrm{eff}}^2}\right) + \mathcal{O}(x) \neq 0 \qquad (\forall\, k_T > 0),$$
   with $\kappa_f = 5$ for $f(z) = z(1-z)$ ($q\bar{q}$) and $\kappa_{3q} = 6$ for $f_3 = z_1 z_2 z_3$ (3-quark proton).
4. **Independent Local Covariant Spin-$1/2$ Proton QFT Confirmation:** In the 100% local, renormalizable Brodsky–Hwang–Schmidt / Meissner–Metz–Goeke quark + scalar-diquark proton QFT ($\mu_g = 0$, zero form factors, exact Ward identity), $h_{1L}^{\perp G\,\mathrm{WW}}$ is independently confirmed to be IR/UV-finite and strictly nonzero at subeikonal order.

## Files

- `proof.md` — Complete self-contained mathematical and perturbative QCD proof (Theorems 1–4).
- `verify_all.py` — Independent symbolic (`sympy`) and numerical (`numpy`, `scipy`) verification suite covering all 7 checks.
- `verification_output.txt` — Exact stdout of `python3 verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `sympy`:

```bash
python3 verify_all.py
```

All 7 verification checks pass with zero warnings in ~1 minute on a single CPU core.
