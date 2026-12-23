# PC-005646: Ancilla-Free High-Dimensional Quantum Teleportation of Transverse Spatial Modes

**Claim:** **Theoretical partial result** — universal converse bounds, exact bosonic Fock-space verification, and theoretical proposals/blueprints across three ancilla-free physical regimes (strictly passive linear optics, passive $`\chi^{(2)}`$ sum-frequency generation, and pre-detection squeezing) for high-dimensional ($`d \ge 3`$) transverse spatial-mode teleportation without auxiliary photons. Because PC-005646 asks for a laboratory single-photon demonstration (`needs_data: true`), Theorem 2's passive scheme reaches only Schmidt number $k=2$, and Theorems 4–5 are proposals awaiting experimental realization, this submission is scoped as a partial result.

## Main Theorems

1. **Theorem 1 (Universal Heralded Measure-and-Prepare & Schmidt-Number-$`k`$ Bounds):** For any trace-non-increasing CP map $`\mathcal{T}(\sigma) = \sum_\ell K_\ell \sigma K_\ell^\dagger`$ with $`\operatorname{rank}(K_\ell) \le k`$—allowing arbitrary state-dependent heralding with any $`\bar{p}_s > 0`$—the probability-weighted ensemble fidelity obeys $`F_{\mathrm{ens}}^{(k)}(d) \le \frac{k+1}{d+1}`$ (Haar or any projective 2-design) and $`F_{\mathrm{ens}}^{(k)}(d, M\text{-MUB}) \le \frac{d+k(M-1)}{Md}`$ ($`M \in \{2,\dots,d+1\}`$ MUBs).
2. **Theorem 2 (Fidelity & Success-Probability Accounting for Ancilla-Free Passive Linear-Optical Teleportation):** Building on the passive 50:50 beam-splitter spatial-mode coincidence projection used in ancilla-free OAM entanglement swapping (Zhang *et al.*, *Nat. Commun.* **8**, 632 (2017), `arXiv:1609.06094`; cf. Yamazaki & Azuma, `arXiv:2407.10893`), a single 50:50 beam splitter, two $`d`$-mode unitary transverse spatial mode sorters (e.g., MPLCs), $2d$ single-photon detectors, and conditional two-mode spatial unitaries achieve exact heralded $`\overline{F}_{\mathrm{LO}}(d) = \frac{3}{d+1} > \frac{2}{d+1}`$, worst-case $`F_{\min}(d) = \frac{2}{d}`$, state-independent $`p_s = \frac{d-1}{d}`$, Choi fidelity $`F_e = \frac{2}{d}`$, and Choi negativity $`\mathcal{N}(J_{\mathrm{her}}) = \frac{1}{2}`$ for all $d \ge 2$ (for $d=3$: $`\overline{F} = 0.750 > 0.500`$ at $`p_s = 2/3`$; unheralded deterministic $`p_s = 1`$: $`\overline{F}_{\mathrm{det}} = 2/3 > 0.500`$), reaching Schmidt number $k = 2$ (below genuine $`d`$-dimensional fidelity $\frac{d}{d+1}$ for $`d \ge 3`$).
3. **Theorem 3 (Sharp Passive Linear-Optical Converse, Exact Pareto Frontier, & Higher-$`D`$ ETF/SIC Saturation):** For any ancilla-free passive linear-optical interferometer, any shared state $`\rho_{A_2 B}`$ on $\mathbb{C}^D \otimes \mathbb{C}^D$ ($`D \ge d`$, including arbitrary hyperentanglement), any PNR/threshold detectors, and any CPTP recovery: $`F_e \le \frac{2}{d}`$, $`\overline{F}_{\mathrm{LO}} \le \frac{3}{d+1}`$, $`p_s^{\max}(d) = \frac{d-1}{d}`$ at optimal fidelity (independent of $`D`$), exact purity-dependent unheralded bound $`F_e^{\mathrm{unher}} \le \frac{1}{d} + \frac{\sqrt{d(d-1)(1 - \mathcal{P}(\rho_B))}}{d^2}`$, exact $D = d$ Pareto frontier saturated by Theorem 2, and exact higher-$`D`$ saturation via $`(d+D)`$-element Equiangular Tight Frames / SIC-POVMs (verified for Tetrahedron SIC, Singer $`(7,3,1)`$ ETF, Hesse SIC, and Singer $`(13,4,1)`$ ETF).
4. **Theorem 4 (Genuine $`d`$-Dimensional $F=1$ Ancilla-Free Teleportation via Passive $`\chi^{(2)}`$ SFG):** Mode-sorted integrated cavity-SFG achieves exact $F=1$ (Schmidt number $`k=d`$) with state-independent $`p_s = p_{\mathrm{SFG}}/d`$ (1-layer, $d$ cavities) or $`p_s = p_{\mathrm{SFG}}`$ ($`d`$-layer cyclic shift, $d^2$ cavities, exact for every finite $`p_{\mathrm{SFG}} \in (0,1]`$), exact $`d`$-mode thermal SPDC multipair fidelity $`F_{\mathrm{non\text{-}post}}^{\mathrm{SFG}}(d,\epsilon) = (1-\epsilon)^{d+1}`$, realistic InGaP operating tables ($`d=3`$: $F=0.9199$; $d=5$: $`F=0.8781 > 5/6`$), and exact bulk Laguerre–Gaussian overlap $`I(\ell,-\ell,0)/I(0,0,0) = \gamma^{|\ell|}`$.
5. **Theorem 5 (Exact Analytical Solution for Pre-Detection Squeezing & Lossy-Detector Depolarizing Identity):** Solves the open scaling law of `arXiv:2412.07353` in exact closed form: $`p_{s,\max}^{(\mathbf{0})}(d) = \frac{1}{d^2}\left(\frac{d}{d+1}\right)^{d+1}`$ at $`r_{\mathrm{opt}} = \operatorname{arctanh}(1/\sqrt{d+1})`$, exact equal-$`n`$ PNR series, exact isotropic depolarizing channel under finite efficiency $`\eta \in (0,1]`$ via $`A_{11}A_0 - A_{01}^2 \equiv B_1^2`$, exact MP threshold $`\eta_{\mathrm{crit}}^{\mathrm{MP}}(d, r_{\mathrm{opt}}) = 1 - \frac{1}{\sqrt{d+1}}`$, and $`\lim_{r\to\infty} F^{(\mathbf{0})} = 1`$ for any $`\eta > 0`$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof and experimental blueprints (Theorems 1–5).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` bosonic Fock-space and symbolic verification suite (6 suites).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
