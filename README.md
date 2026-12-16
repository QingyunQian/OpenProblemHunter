# OpenProblemHunter

A curated collection of self-contained, machine-verified solutions and rigorous progress on open research problems in theoretical physics and mathematical physics (targeting **OpenRSI Physics Commons** and related open-problem registries).

- **Author**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **Verification Standard** Each entry includes a mathematical proof, a reproducible check, verbatim output, a work log and redacted activity. Run `python3 -IS verify_all.py` from the problem folder. PC-002370 uses only the Python standard library. PC-90083 and PC-90084 share a folder. PC-90089 has its own verifier. Their quick checks use standard-library Python and their complete verification also requires C++20 and OpenMP. Both workflows use exact arithmetic for proof assertions.
- **License**: Unless otherwise noted in a subfolder, text and data are licensed under **CC BY 4.0** and code under **Apache-2.0**.

---

## Solved Problems in This Repository

| Problem ID | Directory | Domain | Headline Result | Verifier |
| :--- | :--- | :--- | :--- | :--- |
| **`PC-002370`** | [`problems/PC-002370-photon-graviton-halfspace/`](problems/PC-002370-photon-graviton-halfspace/) | High-Energy Theory / Gravitation | Infrared-finite DD-strip positivity bounds on 4D Einstein–Maxwell EFT ($4\alpha_1 \mp \beta/M_{\mathrm{Pl}}^2$ and $\alpha_2$); exact Neumann zero-mode decoupling, nonlocal Weyl formula, 1D-marginal Bochner obstruction & $\mathbb{R}^2$-PSD Bessel solution, unconditional all-$\ell$/all-$s_\parallel$ PSD proof, 160-bit certified allowances across $\epsilon_{\mathrm{wall}} \in [10^{-8}, 10^{-3}]$ (submitted as `physics-commons#1342`) | `python3 -IS verify_all.py` (6 stages, 160-bit `IV`, `PASS`) |
| **`PC-001963`** | [`problems/PC-001963-vector-maxwell-landscape/`](problems/PC-001963-vector-maxwell-landscape/) | Optics & Photonics / Mathematical Physics | Continuum 3D vector polarization-dependent localization landscape tensor $\mathbf{\Lambda}(\mathbf{r}; k_0, \eta)$ directly from $\varepsilon(\mathbf{r})$ via anti-signed elliptic Maxwell operator $\mathcal{W}_{-\sigma}(k_0)$; non-normal amplitude/polarization & barrier confinement bounds (zero Petermann factor), sharp discontinuous-$\varepsilon$ 3D Maxwell Combes–Thomas decay, exact scalar TM & Filoche–Mayboroda limits, tested on finite grains, a complex Rayleigh–Bloch pole and a five-probe trace envelope in a $12\times 12\times 14$ slab ($\rho=0.443$) (submitted as `physics-commons#1369`) | `python3 -IS verify_all.py` (5 stages, 160-bit `IV`, `PASS`) + `benchmark_3d_dense_slab.py` (3 benchmarks, `PASS`) |
| **`PC-090083`** | [432-qubit Tanner code](problems/PC-090083-PC-090084-tanner-distance/) | Quantum information | $d_X=29$, $d_Z=30$, $d=29$ | `python3 -IS verify_all.py --length 432` |
| **`PC-090084`** | [468-qubit Tanner code](problems/PC-090083-PC-090084-tanner-distance/) | Quantum information | $d_X=31$, $d_Z=29$, $d=29$ | `python3 -IS verify_all.py --length 468` |
| **`PC-090089`** | [648-qubit Tanner code](problems/PC-090089-tanner-distance/) | Quantum information | $d_X\ge28$, $d_Z=28$, $d=28$ | `python3 -IS verify_all.py` |
| **`PC-004387`** | [`problems/PC-004387-sugra-exponential-completion/`](problems/PC-004387-sugra-exponential-completion/) | High-Energy Theory / Supergravity & S-Matrix | Complete higher-point obstruction ruling out all non-string massive product-reconstructed exponential 4-pt amplitudes in 4D $\mathcal{N}=8$ SUGRA (allowing unbounded spin): explicit exact-$\mathbb{Q}$ rational 5-pt one-level amplitude $\mathcal{M}_5^{\mathrm{1-level}}(c_5,c_6)$ passes all 10 massless poles and Weinberg $S^{(0)}$ / Cachazo–Strominger $S^{(1)}$ soft theorems yet fails massive factorization; model-independent 5-pt & direct 6-pt Picard–Lefschetz branch-cut & real $2\to 3$/$2\to 4$ resonance-blowup obstruction forces shift closure $S+\sigma_1\subset S$; exact Gamma-shift collapse proves spin-2 ghost $c_2(S)\le -1/(6\alpha_*(\alpha_*-1))<0$ for every offset generator, leaving only pure $\mathcal{N}=8$ SUGRA and Virasoro–Shapiro | `python3 -IS verify_all.py` (6 stages, exact `Fraction` + Cauchy-deformed PL, `PASS`) |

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
