# PC-12991: Extended Supersymmetry and the Quartic Massive-Graviton Potential

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** Physics Commons `PC-12991` (field: `gravitation`)  
**Verdict:** **Full solution (Negative — Disproved with exact constructive proof and complete classification).**

## Main Result

For tree-level four-graviton scattering around four-dimensional Minkowski space in a theory of a single isolated massive spin-2 long multiplet with zero central charges and either $\mathcal{N}=4$ (16 supercharges) or $\mathcal{N}=3$ (12 supercharges) supersymmetry, **the massive supersymmetry Ward identities (SWIs) do not force the zero-derivative four-graviton potential onto the one-dimensional ghost-free dRGT affine line**.

Specifically, expanding the dRGT potential around $\eta_{\mu\nu} = \operatorname{diag}(-1,1,1,1)$ with $g_{\mu\nu} = \eta_{\mu\nu} + \frac{2}{M_P}h_{\mu\nu}$ for transverse-traceless fluctuations $h_{\mu\nu}$ gives
$$
\mathcal{L}_{\mathrm{pot}}^{(4)}\Big|_{\mathrm{TT}}
= \frac{m^2}{M_P^2}\Big[A_1\,\operatorname{tr}(h^4) + A_2\,\big[\operatorname{tr}(h^2)\big]^2\Big],
\qquad
L_{\mathrm{dRGT}}:\; A_1 + 2A_2 = -\frac{3}{8}.
$$
We establish four main results:

1. **Exact constructive disproof via two purely local contact superamplitudes $\mathcal{O}_1, \mathcal{O}_2$ (Theorem 2).** Using the $Q$-invariant massive pair Grassmann variables $\eta^I_{a,ij}$ and the $SL(2,\mathbb{C})$-exchange-symmetric $SU(\mathcal{N})_R$ bilinears $T^{(ij)}_{ab} = \frac{1}{2}\epsilon_{IJ}\eta^J_{a,ij}\eta^I_{b,ij} = T^{(ji)}_{ab}$, we construct two explicitly local, $S_4$-symmetric, $SU(\mathcal{N})_R \times U(1)_R$-invariant four-point contact superamplitudes $\mathcal{O}_1^{\mathcal{N}}, \mathcal{O}_2^{\mathcal{N}}$ (for both $\mathcal{N}=4$ and $\mathcal{N}=3$) whose four-graviton projections are **purely diagonal, purely zero-derivative** combinations of $\operatorname{tr}(h^4)$ and $[\operatorname{tr}(h^2)]^2$ with zero cross-mixing and zero higher-derivative ($\ge 2$-derivative) contamination. Hence the entire two-dimensional plane $(A_1, A_2) \in \mathbb{R}^2$ is compatible with all $4\mathcal{N}$ massive supercharges.
2. **Exact scalar-partner diagnostic of the ghost-free line.** In the $\mathcal{N}=4$ multiplet, the unique superamplitude lift of dRGT at $\alpha_3 = -1/2$ has the exact crossing-symmetric, spurious-pole-free Clifford-vacuum scalar partner amplitude
   $$
   \mathcal{M}_4^{\mathrm{canon}}(\phi_1,\phi_2,\tilde\phi_3,\tilde\phi_4)
   = -\frac{1}{M_P^2}\left(s^2 - 3m^2 s + \frac{3}{2}m^4\right)\left(\frac{1}{t-m^2} + \frac{1}{u-m^2}\right)
   + \frac{8m^2}{M_P^2}\left(A_1 + 2A_2 + \frac{3}{8}\right).
   $$
   Varying the quartic dRGT parameter $\alpha_4$ along $L_{\mathrm{dRGT}}$ leaves the four-scalar contact amplitude identically zero, whereas stepping off the dRGT line by $\delta \equiv A_1 + 2A_2 + \frac{3}{8} \neq 0$ simultaneously generates $\Lambda_4$-scale $\mathcal{O}(E^8)$ longitudinal graviton scattering $\Delta\mathcal{M}_4(0,0;0,0) = \frac{\delta}{18 m^6 M_P^2}(s^2+t^2+u^2)^2$ and a renormalizable quartic scalar contact term $\propto \frac{m^2\delta}{M_P^2}|\phi|^4$.
3. **Complete $R$-singlet pole sums and $\mathcal{N}=3$ axial-vector exchange (Theorem 3).** At any generic 4-point kinematic configuration, the massive SWIs impose 520 exact linear constraints (rank $105/625$) for $\mathcal{N}=4$ and 280 exact linear constraints (rank $345/625$) for $\mathcal{N}=3$ on the 625-component four-graviton amplitude. For $\mathcal{N}=4$ ($\alpha_3 = -1/2$), pure graviton exchange plus Einstein–Hilbert quartic contact satisfies all 520 SWIs for every $(A_1, A_2) \in \mathbb{R}^2$. For $\mathcal{N}=3$ with general $\alpha_3 \in \mathbb{R}$, supersymmetry forces a parity-odd 1-derivative Chern–Simons-like coupling to the $R$-singlet axial vector $\gamma_\sigma$, $\mathcal{L}_{hh\gamma}^{\mathcal{N}=3} = \frac{\sqrt{6}(\alpha_3 + 1/2)}{M_P}\epsilon^{\mu\nu\rho\sigma} h_{\mu\alpha}\partial_\nu h^\alpha{}_\rho \gamma_\sigma$, whose $s,t,u$-channel exchange restores all 280 $\mathcal{N}=3$ SWIs for every $(\alpha_3, A_1, A_2) \in \mathbb{R}^3$ while scaling at most as $\mathcal{O}(E^6)$ ($\Lambda_3$) across all 625 polarizations.
4. **Exhaustive classification of non-$R$-singlet cubic superamplitudes (Theorem 4).** Allowing non-$R$-singlet cubic superamplitudes with vanishing three-graviton projection **does** alter the four-graviton pole sum—exclusively through spin-0 scalar exchanges (five unique $S_3$-Bose-symmetric scalar sectors $\mathbf{1}_{+4}, \mathbf{10}_{+2}, \mathbf{20}'_0, \overline{\mathbf{10}}_{-2}, \mathbf{1}_{-4}$ for $\mathcal{N}=4$ and three unique $S_3$-Fermi-antisymmetric scalar sectors $\mathbf{3}_{+2}, \mathbf{8}_0, \overline{\mathbf{3}}_{-2}$ for $\mathcal{N}=3$; zero non-$R$-singlet spin-1 couplings exist in either case)—without constraining $(A_1, A_2)$ onto the dRGT line.

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Theorems 1–4.
- [verify_all.py](verify_all.py): Self-contained 6-check symbolic (SymPy) and numerical (NumPy) verification suite.
- [verification_output.txt](verification_output.txt): Recorded stdout from executing `verify_all.py` (all 6 checks pass).
- [log.md](log.md): Chronological research, proof-development, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
