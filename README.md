# OpenProblemHunter

A curated collection of self-contained, machine-verified solutions and rigorous progress on open research problems in theoretical physics and mathematical physics (targeting **OpenRSI Physics Commons** and related open-problem registries).

- **Author**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **Verification Standard** Each entry includes a mathematical proof, a reproducible check, verbatim output, a work log and redacted activity. Run `python3 -IS verify_all.py` from the problem folder. PC-002370 uses the Python standard library and also has a separate rational KK bound check. PC-90083 and PC-90084 share a folder. PC-90089 has its own verifier. Their quick checks use standard-library Python and their complete verification also requires C++20 and OpenMP. Both workflows use exact arithmetic for proof assertions.
- **License**: Unless otherwise noted in a subfolder, text and data are licensed under **CC BY 4.0** and code under **Apache-2.0**.

---

## Solved Problems in This Repository

| Problem ID | Directory | Domain | Headline Result | Verifier |
| :--- | :--- | :--- | :--- | :--- |
| **`PC-002370`** | [Photon–graviton positivity](problems/PC-002370-photon-graviton-halfspace/) | High-energy theory / gravitation | Leading tree-level DD strip allowances with explicit EFT, wall and KK residuals. The single-mode kernel is certified across all partial waves. Two-mode results are grid tests. | `python3 -IS verify_all.py` and `python3 -IS kk_bound.py` |
| **`PC-001963`** | [`problems/PC-001963-vector-maxwell-landscape/`](problems/PC-001963-vector-maxwell-landscape/) | Optics & Photonics / Mathematical Physics | Continuum 3D vector polarization-dependent localization landscape tensor $\mathbf{\Lambda}(\mathbf{r}; k_0, \eta)$ directly from $\varepsilon(\mathbf{r})$ via anti-signed elliptic Maxwell operator $\mathcal{W}_{-\sigma}(k_0)$; non-normal amplitude/polarization & barrier confinement bounds (zero Petermann factor), sharp discontinuous-$\varepsilon$ 3D Maxwell Combes–Thomas decay, exact scalar TM & Filoche–Mayboroda limits, tested on finite grains, a complex Rayleigh–Bloch pole and a five-probe trace envelope in a $12\times 12\times 14$ slab ($\rho=0.443$) (submitted as `physics-commons#1369`) | `python3 -IS verify_all.py` (5 stages, 160-bit `IV`, `PASS`) + `benchmark_3d_dense_slab.py` (3 benchmarks, `PASS`) |
| **`PC-090072`** | [H33 cyclic lifted product](problems/PC-090072-h33-distance/) | Quantum information | $d_X=d_Z=d=18$ for the $[[2970,1188]]$ code. | `sh run.sh` |
| **`PC-090083`** | [432-qubit Tanner code](problems/PC-090083-PC-090084-tanner-distance/) | Quantum information | $d_X=29$, $d_Z=30$, $d=29$ | `python3 -IS verify_all.py --length 432` |
| **`PC-090084`** | [468-qubit Tanner code](problems/PC-090083-PC-090084-tanner-distance/) | Quantum information | $d_X=31$, $d_Z=29$, $d=29$ | `python3 -IS verify_all.py --length 468` |
| **`PC-090089`** | [648-qubit Tanner code](problems/PC-090089-tanner-distance/) | Quantum information | $d_X\ge28$, $d_Z=28$, $d=28$ | `python3 -IS verify_all.py` |
| **`PC-090107`** | [1120-qubit lifted Tanner code](problems/PC-090107-lifted-distance/) | Quantum information | $d_Z=d=31$, $d_X\ge40$ for case 8. | `sh run.sh 4` |
| **`PC-004387`** | [`problems/PC-004387-sugra-exponential-completion/`](problems/PC-004387-sugra-exponential-completion/) | High-Energy Theory / Supergravity & S-Matrix | Complete higher-point obstruction ruling out all non-string massive product-reconstructed exponential 4-pt amplitudes in 4D $\mathcal{N}=8$ SUGRA (allowing unbounded spin): explicit exact-$\mathbb{Q}$ rational 5-pt one-level amplitude $\mathcal{M}_5^{\mathrm{1-level}}(c_5,c_6)$ passes all 10 massless poles and Weinberg $S^{(0)}$ / Cachazo–Strominger $S^{(1)}$ soft theorems yet fails massive factorization; model-independent 5-pt & direct 6-pt Picard–Lefschetz branch-cut & real $2\to 3$/$2\to 4$ resonance-blowup obstruction forces shift closure $S+\sigma_1\subset S$; exact Gamma-shift collapse proves spin-2 ghost $c_2(S)\le -1/(6\alpha_*(\alpha_*-1))<0$ for every offset generator, leaving only pure $\mathcal{N}=8$ SUGRA and Virasoro–Shapiro (submitted as `physics-commons#1460`) | `python3 -IS verify_all.py` (6 stages, exact `Fraction` + Cauchy-deformed PL, `PASS`) |
| **`PC-004386`** | [`problems/PC-004386-scalar-parity-weakening/`](problems/PC-004386-scalar-parity-weakening/) | High-Energy Theory / Amplitudes & S-Matrix | Resolves both physical origin and strict three-tier weakening of the 6-pt scalar-parity projection in planar 4D $\mathcal{N}=4$ SYM and $\mathcal{N}=8$ SUGRA: exact no-go for 4D superalgebra/$\mathrm{SU}(4)$/$\mathrm{SU}(8)$/$CP$/$S$/10D $\mathrm{SO}^+(1,9)$ via explicit local witnesses $\mathcal{O}_6^{\mathrm{SYM}}$ ($D^2 F^6$) and $\mathcal{O}_6^{\mathrm{SUGRA}}$ ($D^4 R^6$); positive origin via $D\ge 11$ proper $\mathrm{SO}^+(1,10)$/$\mathrm{SO}(7)$ uplift ($R_7$ with $\det=+1$, sharp vs $D=10$) and 10D bosonic $\mathrm{O}(1,9)$/KLT; strict three-tier weakening $\mathrm{Full}\supsetneq \mathrm{W1}\supsetneq \mathrm{W2}\supsetneq \mathrm{W3}$ (down to codimension-6 2D subloci: SUGRA forward-pair jet $\mathcal{C}_0^{(1)}$ Euler PDE, SYM $\mathcal{S}_1\cup\mathcal{S}_2\cup\mathcal{C}_0^{(1)}$ exact perfect-square ODE forcing $D(s)=\pi\alpha' s\cot(\pi\alpha' s)$ to all orders), rescuing $\mathrm{SU}(8)$ $w_{4,1}$ at $\mathcal{O}(s^4)$ with explicit local Witnesses 1–3 (submitted as `physics-commons#1475`) | `python3 -IS verify_all.py` (6 stages, exact $\mathbb{F}_P$ & $\mathbb{Q}$, `PASS`) |
| **`PC-005002`** | [`problems/PC-005002-galileon-ghost-condensate-bounds/`](problems/PC-005002-galileon-ghost-condensate-bounds/) | High-Energy Theory / Cosmology & Positivity | Derives background-native UV consistency bounds for cosmological ghost condensates and Covariant Galileons without $\phi=0$ or $S$-matrix analyticity: excludes $P'(X_0)<0$, $c_s^2>1$, $c_4<0$; proves exact Herglotz–Nevanlinna & dS $\nu=3/4$ Hankel Paley–Wiener ceiling $\Lambda_k \le M^2/(2\bar M)$, non-vanishing microcausality integral $I_{\mathrm{GC}}(k,\xi)$, exact $\mathbb{Q}$ shift-current $\langle J^0 J^0\rangle_R$ $\ell=5$ lower bounds ($\ge \bar M^4/M^4$ unitary, $\ge \frac{4}{27}\bar M^4/M^4$ covariant) & Stieltjes ceiling $M_{\mathrm{UV}}\le M^2/\bar M$ (vs $U(1)$ UV model $c_{2n}>0$); proves 100% no-go across all `5403 / 5403` parameter-space points of the 4-parameter self-accelerating Covariant Galileon tracker below $\Omega_{\mathrm{DE}}^*=(\sqrt{97+16\Omega_r}-9)/8$; excludes $\mathcal{L}_5$/$\mathcal{L}_4$ off-tracker branches and isolates late-approaching $\mathcal{L}_3$ plus gauged/Extended Galileon bounds (submitted as `physics-commons#1516`) | `python3 -IS verify_all.py` (6 stages, exact $\mathbb{Q}(i)$ + Hankel + RK4, `PASS`) |
| **`PC-006238`** | [`problems/PC-006238-supergravity-double-copy-obstruction/`](problems/PC-006238-supergravity-double-copy-obstruction/) | High-Energy Theory / Supergravity & Double Copy | Disproves universal tree-level double-copy constructibility for local, unitary, two-derivative flat-vacuum supergravities via explicit $V\equiv 0$ counterexamples (Model 1A $\mathcal{N}=1$ Einstein–Maxwell–Chiral $f(\Phi)=1+\sum_{k\ge 2}\frac{c_{k+2}}{k!}\kappa^k\Phi^k$; Model 1B $\mathcal{N}=2$ $n_V=1$ non-homogeneous prepotential $F(X)$; Model 2 $\mathcal{N}=1$ pure chiral $K(\Phi,\bar\Phi)$): certifies exact 256-component 4D contact propagator $\langle F^+_{ab}F^+_{cd}\rangle$, special-Kähler coset cancellation $C-\frac{1}{2}A^2=0$ vs. obstruction $D-\frac{1}{2}B^2=\operatorname{diag}(0,-\frac{i}{2}c_4)$, exhaustive 225-split Class-I (2-derivative + Lie-algebra Higgsing $(T^1\varphi_{\mathrm{phys}})^\dagger(T^b v)\equiv 0$ + unitarity positivity) and Class-II (all-orders BCJ $F^3$/$\partial\varphi(F^+)^2$ contamination) no-go theorems, and unbounded moduli parameter bounds defeating finite-content double copies (submitted as `physics-commons#1631`) | `python3 -IS verify_all.py` (6 stages, exact $\mathbb{Q}(i)$ + $\mathbb{F}_P$ + 256-tensor, `PASS`) |
| **`PC-003385`** | [`problems/PC-003385-infinite-spin-tower-obstruction/`](problems/PC-003385-infinite-spin-tower-obstruction/) | High-Energy Theory / S-Matrix & Bootstrap | Disproves both infinite spin tower ansätze $A_{su}$ and $A_{stu}$ ($c>0$, $s+t+u=0$) in all $d\ge 3$ under standard locality, meromorphic factorization, optical-theorem unitarity, and vacuum stability (allowing arbitrary spin-$J$ degeneracy at mass $m$): certifies exact all-$d$ ($d=3,4,5,6$) spin weights & universal decay $(1+\sqrt{2})^{-1}$; proves $A_5(X_0;\phi^4)$ & $A_6(\phi^6)$ overlapping-pole obstruction with exact rational $2\to 3$/$3\to 3$ witnesses forcing $L^2(S^{d-2})$ failure, Bernstein exponential spin blowup ($\ge 1+\sqrt{2}$ for $s>2m^2$, $>1$ for $s>(2\sqrt{2}-1)m^2$), and $\operatorname{Im} A_{\mathrm{1\text{-}loop}}(X_0\phi\to X_0\phi)=+\infty$; establishes finite-coupling breakdown $J_*(c)\sim\ln(1/c)/\ln(1+\sqrt{2})$, elastic-width accumulation $m\Gamma_J\propto c(3-2\sqrt{2})^J\to 0^+$ at $s=m^2$, and $\lambda_{\mathrm{eff}}=-c<0$; refutes Calisto–Cheung (`arXiv:2606.26450`) via 1-loop self-energy $(x-1)^{-1/2}$ threshold blowup ($3.3\times 10^4\times$ unitary spin sum at $x=1.001$), $\Gamma_2(0)<0$, absent $\phi+X_J$ cuts, physical-sheet $-t>4m^2$ cuts, and spurious $(m^2-t)^{-2},(m^2-u)^{-2}$ prefactors (Pending posting) | `python3 -IS verify_all.py` (6 stages, exact $\mathbb{Q}(\ln 2)$ + 160-digit `Decimal`, `PASS`) |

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
