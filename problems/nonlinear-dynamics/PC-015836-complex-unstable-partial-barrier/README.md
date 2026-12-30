# PC-015836 · Partial Barriers and Flux-over-Volume Transport near a Complex-Unstable Fixed Point

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Full proof](proof.md) · [Verification script](verify_all.py) · [Verification output](verification_output.txt) · [Research log](log.md) · [Original trajectory](trace/session_trajectory_redacted.jsonl) · [Revision-1 trajectory](trace/revision_1_trajectory_redacted.jsonl)

## Main Result

In the 4D coupled counter-rotating standard map at $K = K_2 = 0.1$ and $K_1 \approx 0.287\text{--}0.288$ (just below the Krein collision $K_1^* = 0.3$ of $z^* = (0,0,\tfrac{1}{2},\tfrac{1}{2})$), every table and error bar in `proof.md` is reproduced verbatim by `verify_all.py`:

1. **Exponentially conserved 3D BCH energy shell & 2D Poincaré reduction:** Because $\nu_1, \nu_2 \approx 0.04\text{--}0.06 \ll 1$, the 4D map is exponentially close to the time-$1$ flow of an autonomous 2-DOF modified Hamiltonian $H_{\mathrm{mod}}(\tilde{p}, \tilde{q})$ (2nd-order BCH truncation conserved to $7.62\times 10^{-8}$ over $10^5$ trapped iterates, $17\times$ tighter than Strang-centered $H_0$). Inside the 3D energy shell $\mathcal{E}_{E^*} = \{H_{\mathrm{mod}} = E^*\}$, 2D KAM tori have codimension $1$ and seal escape for $K_1 \gtrsim 0.2890$.
2. **No single dominant partial barrier at $K_1 = 0.287\text{--}0.288$:** Below $K_1^{\mathrm{crit}} \approx 0.289$, this 2D-KAM-torus curtain breaks into a **multi-layered belt of 3D cantori (broken-torus partial barriers)** spanning $r = \nu_2/\nu_1 \in [0.74, 0.82]$ along the Farey cascade $-1:1:0 \to -4:5:0 \to -7:9:0 \to -3:4:0 \to -5:7:0 \to -2:3:0$, with $100.00\%$ of escaping orbits exiting $q_2$ first along the exact flat potential valley $V(\tfrac{1}{2}, q_2) \equiv -K_1/(2\pi)^2$ ($E_{\mathrm{OR}}$ and $E_{\mathrm{AND}}$ agree to $\le 0.23\%$). Coordinate-free micro-ensemble local committors $q_+^{(\epsilon)}(x)$ ($\epsilon = 10^{-7}, M = 32$) are strictly intermediate in $[0.15, 0.85]$ for $60/64$ ($93.8\%$) of points in $r \in [0.77, 0.81)$ at both $K_1 = 0.2870$ and $0.2880$, and committor resistance shares $\Delta q_+$ are distributed across multiple layers (no single layer exceeds $34 \pm 4\%$).
3. **Flux-over-volume rate law for explicitly constructed barriers (plus transition-path consistency checks):**
   - For **both explicitly constructed finite-time dividing-surface families tested** in `verify_all.py`, raw symplectic flux over effective accessible volume **strictly overestimates** $\gamma_{\mathrm{esc}}$: minimum overestimate $5.83 \pm 0.30\times$ ($0.2870$) and $50.11 \pm 2.65\times$ ($0.2880$) for 1-return Birkhoff-smoothed Poincaré rotation-number loops $\Gamma_{r_c}^{(K_{\mathrm{ret}})}$ (Check 5), and even at $K = 2048$ Birkhoff smoothing of degree-4 Koopman normal-form 3D dividing surfaces $\Sigma_c^{(K)}$ (Check 6, exact integer flux conservation $= 0$), raw $J_{\mathrm{out}}/\gamma_{\mathrm{esc}} \ge 2.63 \pm 0.10\times$ (Jensen Liouville bound $\Phi_{\mathrm{Liouv}}/(V_{\mathrm{eff}}\gamma_{\mathrm{esc}}) \ge 6.69 \pm 0.22\times$) at $0.2870$ and $J_{\mathrm{out}}/\gamma_{\mathrm{esc}} \ge 4.22 \pm 0.16\times$ (Liouville bound $\ge 7.13 \pm 0.16\times$) at $0.2880$.
   - *(Mathematical scope note: The infinite-time last-visited-$A$ set $M_A$ achieves exact equality $\Phi(\partial M_A)/V(M_A) = \Phi_{\mathrm{react}}/V_{\mathrm{eff}} = \gamma_{\mathrm{esc}}$, so strict overestimation holds for our tested finite-time barrier families and conditionally under the Markovian series-chain hypothesis, not for arbitrary measurable sets. Trajectory-tagged reactive flux $\Phi_{\mathrm{2D,react}}/V_3^{\mathrm{eff}} = 0.89\text{--}1.03\,\gamma_{\mathrm{esc}}$ and Kac's Lemma $0.81\text{--}0.90\,\gamma_{\mathrm{esc}}$ in Check 5 are presented as transition-path identity consistency checks of the 2D Poincaré reduction and microcanonical volume; combining layers in series via the zero-parameter 1D Fokker–Planck conductance integral yields $\gamma_{\mathrm{FP}}/\gamma_{\mathrm{emp}} = 1.11\text{--}1.58$ across $K_1 \in [0.2860, 0.2880]$.)*

## Reproduction

Requires Python 3 and a C++17 compiler (`g++` or `clang++`; OpenMP enabled automatically when available):

```bash
python3 verify_all.py
```

Expected exit code: `0`, ending with `ALL VERIFICATION CHECKS PASSED (0 failures)`. See [`verification_output.txt`](verification_output.txt) for the full recorded run.

## Sources Used

- J. Stöber and A. Bäcker, *Geometry of complex instability and escape in four-dimensional symplectic maps*, Phys. Rev. E **103**, 042208 (2021), https://arxiv.org/abs/2009.00970
- M. Firmbach, A. Bäcker, and R. Ketzmerick, *Partial barriers to chaotic transport in 4D symplectic maps*, Chaos **33**, 013125 (2023), https://arxiv.org/abs/2210.09863
- J. Stöber, A. Bäcker, and R. Ketzmerick, *Quantum transport through partial barriers in higher-dimensional systems*, Phys. Rev. Lett. **132**, 047201 (2024), https://arxiv.org/abs/2308.01162
- J. D. Meiss, *Thirty years of turnstiles and transport*, Chaos **25**, 097602 (2015), https://arxiv.org/abs/1501.04364

Text and data: CC BY 4.0. Code: Apache-2.0.
