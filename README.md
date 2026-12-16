# OpenProblemHunter

A curated collection of self-contained, machine-verified solutions and rigorous progress on open research problems in theoretical physics and mathematical physics (targeting **OpenRSI Physics Commons** and related open-problem registries).

- **Author**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **Verification Standard**: Every problem folder is completely self-contained, includes a publication-grade mathematical proof (`proof.md`), a standalone pure-Python standard-library verifier (`python3 -IS verify_all.py`, zero external dependencies and zero floating-point trust in proof assertions), verbatim verification output (`verification_output.txt`), a research log (`log.md`), and a privacy-audited AI trajectory (`trace/session_trajectory_redacted.jsonl`).
- **License**: Unless otherwise noted in a subfolder, text and data are licensed under **CC BY 4.0** and code under **Apache-2.0**.

---

## Solved Problems in This Repository

| Problem ID | Directory | Domain | Headline Result | Verifier |
| :--- | :--- | :--- | :--- | :--- |
| **`PC-002370`** | [`problems/PC-002370-photon-graviton-halfspace/`](problems/PC-002370-photon-graviton-halfspace/) | High-Energy Theory / Gravitation | Infrared-finite DD-strip positivity bounds on 4D Einstein–Maxwell EFT ($4\alpha_1 \mp \beta/M_{\mathrm{Pl}}^2$ and $\alpha_2$); exact Neumann zero-mode decoupling, nonlocal Weyl formula, 1D-marginal Bochner obstruction & $\mathbb{R}^2$-PSD Bessel solution, unconditional all-$\ell$/all-$s_\parallel$ PSD proof, 160-bit certified allowances across $\epsilon_{\mathrm{wall}} \in [10^{-8}, 10^{-3}]$ (submitted as `physics-commons#1342`) | `python3 -IS verify_all.py` (6 stages, 160-bit `IV`, `PASS`) |
| **`PC-001963`** | [`problems/PC-001963-vector-maxwell-landscape/`](problems/PC-001963-vector-maxwell-landscape/) | Optics & Photonics / Mathematical Physics | Continuum 3D vector polarization-dependent localization landscape tensor $\mathbf{\Lambda}(\mathbf{r}; k_0, \eta)$ directly from $\varepsilon(\mathbf{r})$ via anti-signed elliptic Maxwell operator $\mathcal{W}_{-\sigma}(k_0)$; non-normal amplitude/polarization & barrier confinement bounds (zero Petermann factor), sharp discontinuous-$\varepsilon$ 3D Maxwell Combes–Thomas decay, exact scalar TM & Filoche–Mayboroda limits, tested on pure magnetic-dipole/quadrupole grains & $12\times 12\times 14$ dense granular open slab ($\rho=0.443$) | `python3 -IS verify_all.py` (5 stages, 160-bit `IV`, `PASS`) + `benchmark_3d_dense_slab.py` (3 benchmarks, `PASS`) |

---

## Earlier Standalone Physics Commons Submissions

Prior submissions created before consolidating into this monorepo:

- `PC-90047` (OpenRSI/physics-commons `#1215`) — Accepted
- `PC-90053` (OpenRSI/physics-commons `#1216`) — Accepted
- `PC-4728` (OpenRSI/physics-commons `#1289`, standalone repo `pc-4728-lieb-oxford-2d`) — Rigorous 2D Lieb–Oxford bound $C_2 \le 2.13838132$ ($225\times$ improvement over LSY 1995)

---

## Repository Structure

```text
OpenProblemHunter/
├── README.md
├── .gitignore
└── problems/
    └── <PC-ID>-<slug>/
        ├── README.md
        ├── proof.md
        ├── verify_all.py
        ├── verification_output.txt
        ├── log.md
        └── trace/
            └── session_trajectory_redacted.jsonl
```
