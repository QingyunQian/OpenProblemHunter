# PC-015836 · Partial Barriers and Flux-over-Volume Transport near a Complex-Unstable Fixed Point

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Full proof](proof.md) · [Verification script](verify_all.py) · [Verification output](verification_output.txt) · [Research log](log.md) · [Redacted AI trajectory](trace/session_trajectory_redacted.jsonl)

## Main Result

In the 4D coupled counter-rotating standard map at $K = K_2 = 0.1$ and $K_1 \approx 0.287\text{--}0.288$ (just below the Krein collision $K_1^* = 0.3$ of $z^* = (0,0,\tfrac{1}{2},\tfrac{1}{2})$):

1. **Exponentially conserved 3D BCH energy shell & 2D Poincaré reduction:** Because $\nu_1, \nu_2 \approx 0.04\text{--}0.06 \ll 1$, the 4D map is exponentially close to the time-$1$ flow of an autonomous 2-DOF modified Hamiltonian $H_{\mathrm{mod}}(\tilde{p}, \tilde{q})$ (2nd-order BCH truncation conserved to $7.6\times 10^{-8}$ over $10^5$ trapped iterates, $17\times$ tighter than Strang-centered $H_0$). Inside the 3D energy shell $\mathcal{E}_{E^*} = \{H_{\mathrm{mod}} = E^*\}$, 2D KAM tori have codimension $1$ and completely seal escape for $K_1 \gtrsim 0.2890$.
2. **No single dominant partial barrier at $K_1 = 0.287\text{--}0.288$:** Below $K_1^{\mathrm{crit}} \approx 0.289$, this 2D-KAM-torus curtain breaks into a **multi-layered belt of 3D cantori (broken-torus partial barriers)** spanning $r = \nu_2/\nu_1 \in [0.74, 0.82]$ along the Farey cascade $-1:1:0 \to -4:5:0 \to -11:14:0 \to -7:9:0 \to -10:13:0 \to -3:4:0 \to -5:7:0 \to -2:3:0$, with $100\%$ of escaping orbits exiting $q_2$ first along the exact flat potential valley $V(\tfrac{1}{2}, q_2) \equiv -K_1/(2\pi)^2$. Coordinate-free micro-ensemble local committors $q_+^{(\epsilon)}(x)$ ($\epsilon = 10^{-7}$) are unimodally intermediate across $r \in [0.77, 0.81)$, committor resistance is distributed across multiple layers (no single barrier $> 50\%$, even at $K_1 = 0.2885$ where the last-to-break noble cantorus near $r \approx 0.783\text{--}0.790$ becomes tightest), and transition-path durations $\langle \tau_{\mathrm{TP}} \rangle$ explode $187\times$ with $K_1$.
3. **Flux-over-volume rate law:** Raw one-step / one-return symplectic flux over accessible trapped volume across **any single local dividing surface** strictly overestimates $\gamma_{\mathrm{esc}}$ by the inverse transmission factor $1/\kappa > 1$ ($\ge 2.1\times$ at $0.2870$, $\ge 5.2\times$ at $0.2880$ even after $K=2048$ Birkhoff smoothing; $5.8\times$–$55\times$ on 1-return Poincaré loops). Conversely, the **surface-invariant reactive (series-conductance) flux** divided by the exact effective accessible volume, $\Phi_{\mathrm{2D,react}}/V_3^{\mathrm{eff}}(E^*) = \Phi_{4,\mathrm{react}}/V_{4,\mathrm{eff}}$ (verified directly by zero-QSD-assumption uniform 2D Liouville Monte Carlo on $\mathcal{S}_{E^*}$ and independently by Kac's Lemma and a zero-parameter 1D Fokker–Planck conductance integral), quantitatively reproduces $\gamma_{\mathrm{esc}}(K_1)$ across two full orders of magnitude ($K_1 \in [0.2850, 0.2880]$).

## Reproduction

Requires Python 3 and a C++17 compiler (`g++` or `clang++`; OpenMP enabled automatically when available):

```bash
python3 verify_all.py
```

Expected exit code: `0`, ending with `ALL VERIFICATION CHECKS PASSED (0 failures)`. See [`verification_output.txt`](verification_output.txt) for a full recorded run.

## Sources Used

- J. Stöber and A. Bäcker, *Geometry of complex instability and escape in four-dimensional symplectic maps*, Phys. Rev. E **103**, 042208 (2021), https://arxiv.org/abs/2009.00970
- M. Firmbach, A. Bäcker, and R. Ketzmerick, *Partial barriers to chaotic transport in 4D symplectic maps*, Chaos **33**, 013125 (2023), https://arxiv.org/abs/2210.09863
- J. Stöber, A. Bäcker, and R. Ketzmerick, *Quantum transport through partial barriers in higher-dimensional systems*, Phys. Rev. Lett. **132**, 047201 (2024), https://arxiv.org/abs/2308.01162
- J. D. Meiss, *Thirty years of turnstiles and transport*, Chaos **25**, 097602 (2015), https://arxiv.org/abs/1501.04364

Text and data: CC BY 4.0. Code: Apache-2.0.
