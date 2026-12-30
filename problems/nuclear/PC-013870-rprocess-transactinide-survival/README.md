# PC-013870: Survival of $r$-Process Progenitors to Transactinides During Beta Decay

Complete analytical, forensic, and multi-model numerical resolution of Physics Commons open problem **PC-013870** ([official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013870/)).

**Author:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Summary of Main Results

1. **Exact Absorbing-Chain Decomposition, Four-Way Verification & Kilonova Epochs (Theorem 1):**
   - Proves unique non-negative fundamental matrix $\mathbf{G} = (\mathbf{I}-\mathbf{Q})^{-1}$, exact channel-exhaustion unitarity $h_{\mathcal{T}} + h_{\beta f} + h_{\mathrm{sf}} + h_{nf} + h_{\mathrm{low}} \equiv 1$ ($\le 2.22\times 10^{-16}$), and exact equivalence to the infinite-time stiff Bateman matrix exponential, verified four ways (sparse LU, adaptive `Radau` ODE to `1.67e-16`, L-stable `SDIRK2` to `3.89e-16`, and $10^6$-trajectory Gillespie kinetic Monte Carlo at `z = 0.83σ`).
   - Across five published fission-barrier and four mass models (`FRDM2012+FRLDM2015`, `HFB27+HFB14`, `BSkG3`, `FRDM12/HFB27+ETFSI`, `WS4+FRLDM15`) under Möller (2019) $\beta$-decay rates and Karpov (2012) SF at $\tau_n = 0$, inclusive entry from $^{304}\mathrm{Cm}$ spans $P_{\mathrm{hit}}(Z \ge 104 \mid {}^{304}\mathrm{Cm}) = 1.99\times 10^{-18}$ to $1.92\times 10^{-10}$, with extinct live abundance at $t \ge 7.5\,\mathrm{hr}$ ($\le 7.3\times 10^{-18}$), whereas $^{294}\mathrm{Pu}$ reaches $P_{\mathrm{live}}(Z \ge 104; 7.5\,\mathrm{hr}) = 5.29\times 10^{-8}$ in `FRDM2012+FRLDM2015 (BeoH)`, matching Holmbeck et al. (2023) Fig. 14 (`Zchains`).

2. **Forensic Resolution of Holmbeck et al. (2023) Fig. 12 & Multi-Neutron Dispersion Bound (Theorem 2):**
   - Tracing rounded $\langle n\rangle$ from Möller (2019) reproduces the exact 14-step $^{304}\mathrm{Cm} \to {}^{290}\mathrm{Ds}$ trajectory in Fig. 12(a) of Holmbeck et al. (2023). Proves that their *"about $0.1\%$"* estimate arises from the diagnostic rate ratio $\tilde{p}_i^{\mathrm{diag}} = \lambda_\beta^{\mathrm{tot}} / (\lambda_\beta^{\mathrm{tot}} + P_{\beta f}\lambda_\beta^{\mathrm{tot}} + \lambda_{\mathrm{sf}})$ double-counting $\lambda_{\beta f}$ inside $\lambda_\beta^{\mathrm{tot}}$ and flooring $P_{\beta f} \to 1$ walls at $0.500$, yielding $\prod \tilde{p}_i^{\mathrm{diag}} = 0.1213\%$.
   - Under the physically disjoint probability $(1 - P_{\beta f})\lambda_\beta^{\mathrm{tot}}/(\lambda_\beta^{\mathrm{tot}} + \lambda_{\mathrm{sf}} + \lambda_\alpha)$, the single path vanishes identically ($P_{\beta f} = 1.000$ wall), while exact 2D Markov multi-neutron wing leakage ($A = 299\text{--}304$) yields $P_{\mathrm{hit}}(Z \ge 104) = 1.921\times 10^{-10}$ and $P_{\mathrm{hit}}(^{290}\mathrm{Ds}) = 0$ (`BeoH`) / $6.59\times 10^{-52}$ (`HF`), fully reconciling Fig. 12 with Fig. 14. Even without fission ($B_f \to \infty$), combinatorial $\beta x n$ dispersion bounds $P_{\mathrm{first}}(^{290}\mathrm{Ds} \mid {}^{304}\mathrm{Cm}) \le 0.3049$ (`Möller 2019`) and $1.26\times 10^{-4}$ (`Marketin 2016`).

3. **Exact Multi-Parent Adjoint Elasticity & Universal Critical Barrier Shift $\Delta B_f^{\mathrm{crit}}$ (Theorem 3):**
   - Proves the exact Green's-function adjoint identity coupling spontaneous fission at daughter $(Z_j, N_j)$ and multi-chance $\beta\mathrm{df}$ across up to 11 parent nuclides $(Z_j-1, N_j+1+m)$ (verified to $\mathrm{rel\_err} \le 1.57\times 10^{-6}$).
   - Identifies high-mass bypass tunneling ($A = 299\text{--}304$) in `FRLDM2015` and `HFB-14` vs. open $A = 290\text{--}294$ transport in `BSkG3`, and proves that reaching $P_{\mathrm{hit}}(Z \ge 104 \mid {}^{304}\mathrm{Cm}) = 10^{-2}$ requires $\Delta B_f^{\mathrm{crit}} = +1.46$ to $+2.53\,\mathrm{MeV}$ across all five models ($\pm 1.0\,\mathrm{MeV}$ spans $10\text{--}27$ orders of magnitude).

4. **Late Residual Neutron Exposure $\tau_n$: Dyson Formula, Transit-Time Resonance & Dual Role (Theorem 4):**
   - Proves the exact Dyson first-order depletion cross-section functional $\sigma_{\mathrm{eff}}^{\mathrm{tot}}[\hat{\phi}]$ (verified to $\mathrm{rel\_err} \le 6.25\times 10^{-4}$) and exact terminal harmonic-potential projection.
   - Demonstrates strong non-commutativity ($[\mathbf{A}_{\mathrm{dec}}, \mathbf{C}_n] \neq 0$): for $^{304}\mathrm{Cm} \to Z \ge 104$, $\sigma_{\mathrm{eff}}(t_n)$ peaks resonantly at $0.878\,\mathrm{b}$ ($\tau_n^* = 1.16\,\mathrm{b}^{-1}$) for $t_n = 0.10\,\mathrm{s}$ versus $0.0052\,\mathrm{b}$ at $t_n = 100\,\mathrm{s}$ ($1{,}200\times$ variation at $\tau_n = 100\,\mathrm{b}^{-1}$). Proves both early-capture sign reversal ($\sigma_{\mathrm{eff}} = -0.0003\,\mathrm{b}$ in `BSkG3`) / quasi-static capture rebound ($6\,\mathrm{dex}$ in `BSkG3`) and late fission-recycled $(n,\gamma)$ mass-shift off $^{290}\mathrm{Ds}$ into heavier $^{291\text{--}296}\mathrm{Ds}$ isotopes ($7.5\times$ larger than $^{290}\mathrm{Ds}$ at $\tau_n = 100\,\mathrm{b}^{-1}$).

5. **Cross-Model Atlas, $A=290$ $\beta$-Stability Shift, 341-Progenitor Map & 14,000-Sample Sobol UQ (Theorem 5):**
   - Discovers that in `BSkG3`, $Q_{\beta^-}(^{290}\mathrm{Hs}) = -0.890\,\mathrm{MeV} < 0$, closing the $A = 290$ $\beta^-$ chain at $^{290}\mathrm{Hs}$ ($Z=108$) and making $^{290}\mathrm{Ds}$ energetically unreachable via $\beta^-$ decay.
   - Quantifies low-energy first-forbidden feeding (`Marketin 2016`, boosting $^{304}\mathrm{Cm} \to Z \ge 104$ by $5\text{--}12\,\mathrm{dex}$ to $1.01\%$), SF inertia uncertainty ($> 10\,\mathrm{dex}$ at fixed barriers on $^{290}\mathrm{Rf} \to {}^{290}\mathrm{Ds}$), and Ravlić & Nazarewicz (2024/2025) $Z \ge 101$ $\beta$-rate sensitivity ($10\times\text{--}601\times$).
   - Maps all 341 progenitors $(Z_0 \in [92,102], N_0 \in [180,210])$, proving that $N_0 \in [182,192]$ bypasses the $\beta\mathrm{df}$ valley by $3\text{--}6\,\mathrm{dex}$ relative to $N_0 \in [200,210]$, and completes a 14,000-sample Saltelli/Sobol variance decomposition establishing correlated fission-barrier height $B_f$ as the dominant driver of $Z < 104$ transit uncertainty.

## Repository Contents

- [`proof.md`](./proof.md): Complete derivation of Theorems 1–5, numerical tables, forensic diagnosis, astrophysical synthesis, and verified references.
- [`rprocess_survival.py`](./rprocess_survival.py): Self-contained nuclear decay & late-neutron reaction network library.
- [`verify_all.py`](./verify_all.py): Complete offline verification suite (Sections 1–6, 16 automated checks).
- [`data/nuclear_data_heavy.json.gz`](./data/nuclear_data_heavy.json.gz): Verbatim published nuclear physics tables bundle (16 datasets, $88 \le Z \le 118, 136 \le N \le 226$; 256.8 KB).
- [`verification_output.txt`](./verification_output.txt): Complete verbatim output of `verify_all.py`.
- [`log.md`](./log.md): Chronological research and debugging log.
- [`trace/session_trajectory_redacted.jsonl`](./trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [`SHA256SUMS`](./SHA256SUMS): Cryptographic SHA-256 manifest of all committed files.

## Reproduction

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

Requires Python 3.10+, `numpy`, and `scipy` (runs completely offline using `data/nuclear_data_heavy.json.gz`).

Text and data are licensed under CC BY 4.0; code is licensed under Apache-2.0.
