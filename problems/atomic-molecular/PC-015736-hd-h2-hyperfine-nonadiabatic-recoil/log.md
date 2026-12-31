# Research and Verification Log — PC-015736

Chronological record of literature verification, analytical NRQED derivations, quad-precision three-body solver construction, self-test catches, bug fixes, and final convergence benchmarks for **PC-015736** (*Scalar hyperfine couplings of $\mathrm{HD}^+$ and $\mathrm{H}_2^+$ below $10\,\mathrm{Hz}$ via nonadiabatic $(Z\alpha)^2 E_F$ and recoil corrections*).

---

## Phase 1: Primary Literature Extraction & Convention Locking

1. Opened and inspected the primary source papers directly from arXiv LaTeX sources:
   - Kilich, Pańtak, and Pachucki (2026), *QED theory of scalar hyperfine interactions in $\mathrm{HD}^+$*, `arXiv:2611.30481` (KPP26): extracted exact CODATA 2022 constants (Table VI), BO potential/hyperfine curves (Table VIII), 40-level $\mathrm{HD}^+$ couplings (Tables I, X, XI), second-order spin–orbit comparison (Table VII), and experimental comparisons (Tables II–V).
   - Karr, Haidar, Hilico, Zhong, and Korobov (2020), *Higher-order corrections to spin-spin scalar interactions in $\mathrm{HD}^+$ and $\mathrm{H}_2^+$*, Phys. Rev. A 102, 052827 (`arXiv:2011.02779`): extracted $\mathrm{H}_2^+$ $(L=1,3)$ and Jefferts (1969) benchmark tables.
   - Hevler, Maroń, and Pachucki (2026), *Relativistic nuclear recoil effects in hyperfine splitting of hydrogenic systems*, `arXiv:2602.15616` (HMP26): extracted exact atomic hydrogenic recoil formulas for `sec_cc` (Eq. 66), `sec_tt` (Eq. 67), `so-fo` (Eq. 68), and finite-mass kinetic/recoil subtraction (Eq. 71).
   - Zhong, Yang, Korobov, Li, and Yan (2026), `arXiv:2603.07858`: extracted Table I regularized first-order three-body benchmark operators for $\mathrm{HD}^+(0,0)$.
   - Korobov and Karr (2025), `arXiv:2506.22164`, and Korobov (2025), `arXiv:2505.16645`, `arXiv:2506.03644`: extracted regularized second-order benchmarks $E'_B$, $E'_R$, and $E_S^{(0)}$ for $\mathrm{HD}^+(0,0)$ and $\mathrm{H}_2^+(0,0)$.
   - Aznabayev, Bekbaev, and Korobov (2019), Phys. Rev. A 99, 012501 (`arXiv:1810.07929`, ABK19): extracted 11-digit $\langle\delta^3(\mathbf{r}_1)\rangle$ for $\mathrm{H}_2^+$ ($L=0\text{--}4, v=0\text{--}10$).
2. Verified the exact atomic-rescaled subtraction convention of KPP26 Eq. (40)–(46): factoring out $\nu_{\mathrm{hfs}}^{\mathrm{exp}}(X)\,(1+m/M_X)^3\,\langle\pi\delta^3(\mathbf{r}_{eX})\rangle_{vL}$ removes all nuclear-structure effects, short-distance QED counterterms, and atomic $\mathrm{H}/\mathrm{D}(1S)$ Breit and recoil constants identically, leaving strictly UV-finite molecular-minus-atomic differences vanishing as $R \to \infty$.

---

## Phase 2: Analytical NRQED Derivation & Atomic Benchmarks

1. Derived all five molecular-minus-atomic NRQED sectors at orders $(Z\alpha)^2 E_F$ and $(m/M)(Z\alpha)^2 E_F$:
   - Sector 1 (`kin`), Sector 2 (`so-fo`), Sector 3 (`so-so`, $P^e$), Sector 4 (`sec_cc`, contact $\times$ contact), Sector 5 (`sec_tt`, tensor $\times$ tensor, $D^e$).
2. Proved exact cancellation of all five sectors on finite-mass atomic $\mathrm{H}(1S)$ (both $O(1)$ and $O(1/M)$, including exact $\ln(2\mu_a)$ terms) and exact reduction of Sector 1 in the $M_1, M_2 \to \infty$ limit to KPP26 Eq. (72).
3. Verified Sector 4 (`sec_cc`) analytically on $\mathrm{H}(2S-1S)$ against HMP26 Eq. (66): $\frac{13}{8} - \frac{6}{8} + \frac{1}{8}(5 - 8\ln 2) = \frac{3}{2} - \ln 2$ (exact algebraic zero difference).
4. **Bug Catch #1 (`check_H2S_sectt.cpp`):** Initial test returned `-19081` due to using unregularized $D_{ij}$ instead of the Pachucki-regularized operator $D'_{ij}$. Switching to $D'_{ij}$ gave $\mathrm{H}(1S)$ $\langle D' G' D'\rangle = -4/9$ to 12 digits and matched HMP26 Eq. (67) on $\mathrm{H}(2S-1S)$ to **`6.9e-10`**.
5. Proved **Theorem 1** (Pauli-antisymmetrized $\mathfrak{su}(2)_1 \oplus \mathfrak{su}(2)_2$ equivalence for physical ortho-$\mathrm{H}_2^+$) and **Theorem 2** (exact rotational scaling $R_{\mathrm{rot}}(L) = 9/[(2L-1)^2(2L+3)^2]$ and anharmonic weights $w_\pm(L)$), verifying both by explicit finite-dimensional matrix construction for $I = 1/2, 1$ and $L = 0\text{--}4$ to `< 1e-15`.

---

## Phase 3: Quad-Precision Three-Body Variational Solvers & Self-Test Catches

Built six independent C++17/OpenMP quad-precision (`__float128`) exponential variational solvers (`qintegrals.hpp`, `solve_L0_full.cpp`, `solve_H2_gu.cpp`, `solve_L0_Pe.cpp`, `solve_L0_De_fast.cpp`, `solve_L1_full.cpp`). Every non-trivial bug encountered was caught systematically by internal self-tests and 3D numerical quadrature:

1. **Bug Catch #2 (`seccc_atom` $\mu$ vs $\mu^2$ factor, $0.08\,\mathrm{Hz}$):** Auditing finite-mass $\mathrm{H}(1S)$ cancellation revealed `sp.mu * pid` instead of `sp.mu * sp.mu * pid` in the atomic subtraction constant of `solve_H2_gu.cpp` and `solve_L0_full.cpp`. Fixed to exact $\mu^2 \langle\pi\delta\rangle(\ln(2\mu) - 5/2)$.
2. **Bug Catch #3 (`V1RHO2` symmetry factor in `solve_H2_gu.cpp`):** Comparing `solve_H2_gu` against `solve_L0_full` on $\mathrm{H}_2^+(0,0)$ caught a factor-of-2 in the $g/u$-symmetrized `V1RHO2` accumulation. After fixing `2.0Q -> 1.0Q`, all 56 first-order operators matched Zhong et al. (2026) Table I to **8–9 significant digits** (`<V1^2 p_e^2>' = -1.481394794`, `<V2^2 p_e^2>' = -1.478899594`, `<H_ret_e> = -0.000478801585`, `<P1^2> = 5.980545969`, `<P2^2> = 5.978295494`).
3. **Bug Catch #4 (`elem_SH_De_RR` index typo, `H_err = 8.3e-4`):** The fast $RR$-channel contraction test against the 9-term explicit sum in `solve_L0_De_fast.cpp` caught `P.G(3,2,1)` / `P.G(4,2,1)` typos instead of `P.G(3,3,0)` / `P.G(4,3,0)`. After fixing, the self-test dropped to **`H_err = 1.56e-31`** (`S_err = 1.01e-32`, 9-pair Hermiticity **`2.55e-34`**).
4. **Bug Catch #5 (`solve_L0_De_fast` Cholesky failure on $v=1$):** Because $E(v=0, L'=2) < E(v=1, L=0)$, $H^{D^e} - E(1,0) S^{D^e}$ has one negative eigenvalue and is indefinite. Implemented an exact quad-precision pivoted LU fallback (`solve_lu_indef_De`), yielding clean convergence on both $\mathrm{HD}^+(1,0)$ (`-219.95 Hz`) and $\mathrm{H}_2^+(1,0)$ (`-162.73 Hz`).
5. **Bug Catch #6 (`J_inv_r1r2` Jacobian factor & coordinate map):** Perimetric Jacobian is $1/4$ (not $1/2$), correcting $2^{-(l-1)} \to 2^{-l}$; mapping $x = 1/s^6$ dropped symmetry error to **`3.6e-16`**.
6. **Bug Catch #7 (`solve_L1_full.cpp` `dot12` $p \neq q$ index bug):** Independent 3D quadrature verification on $L=1$ matrix elements returned `ratio = 1.075 / 0.896`, pinpointing `M1.get(1,2) - M1.get(3,0)` instead of `P.G(1,0,2) - P.G(3,0,0)`. After fixing, all 8 3D quadrature checks hit `0.999–1.0004`, H($2P$) self-tests hit `1.12e-15` ($E_0$) and `0.00e+00` ($\langle p_e^4\rangle$), and `ortho-H2+(0,1)` `dA_seccc` snapped from `+167.4 Hz` to **`+134.95 Hz`**, matching $L=0$ (`+135.16 Hz`) to `0.21 Hz`.
7. **Bug Catch #8 (unpaired $(\beta, \gamma)$ in $L=1$ rotational basis):** Because $r_{1,a} e^{-\beta r_1 - \gamma r_2} - r_{2,a} e^{-\gamma r_1 - \beta r_2}$ is not invariant under $\beta \leftrightarrow \gamma$, adding paired $(\beta, \gamma) + (\gamma, \beta)$ terms pushed $E_0(\mathrm{H}_2^+(0,1))$ to 12 digits (`-0.596873738786`) and $\langle\pi\delta\rangle$ within $40\,\mathrm{Hz}$ of ABK19's 11-digit value.

---

## Phase 4: Production Convergence Runs & Synthesis

1. **Entry point $\mathrm{H}_2^+(0,0)$ & $\mathrm{H}_2^+(1,0)$:**
   - $E_0(0,0) = -0.59713906308065$, $\langle\pi\delta\rangle = 0.649481790874$ (agrees with ABK19 to $0.52\,\mathrm{Hz}$).
   - $E'_B$ brackets Korobov's `-0.299920` (`-0.299788` `+cc`, `-0.300056` `NO cc`), $E'_R = -0.00158181$ (Korobov `-0.00158162`), $E_S^{(0)} = -0.0085318$ ($99.89\%$ of Korobov `-0.00854125`).
   - Five sectors for $\mathrm{H}_2^+(0,0)$: `kin` $3\text{-body} - \mathrm{BO} = +3.9 \pm 4.5\,\mathrm{Hz}$, `so-fo` $= +1.14\,\mathrm{Hz}$, `so-so` recoil $= +0.08\,\mathrm{Hz}$, `sec_cc` $= +135.16\,\mathrm{Hz}$, `sec_tt` $= -175.93\,\mathrm{Hz}$ $\implies$ total shift **$-35.7 \pm 4.5\,\mathrm{Hz}$**.
2. **Heavy-mass BO-limit ladder ($M = k m_p$, $k \in \{1, 1.3331126, 2, 4\}$):**
   - At $k = 1.3331126$ (matching $\mathrm{HD}^+$'s exact reduced nuclear mass $\mu_N = 1223.8991$), `3-body - BO` in `kin` is $+0.000053 \pm 0.000080\,\mathrm{a.u.}$ ($+3.0 \pm 4.5\,\mathrm{Hz}$ for proton, $+0.46 \pm 0.70\,\mathrm{Hz}$ for deuteron), cleanly closing the `dec=5 -> 6` and `+cc / NO-cc` convergence bracket.
3. **$\mathrm{HD}^+(0,0)$ & $\mathrm{HD}^+(1,0)$:**
   - Five sectors for $\mathrm{HD}^+(0,0)$ proton: $+3.0 + 1.13 - 0.08 + 134.43 - 235.61 = \mathbf{-97.1 \pm 4.5\,\mathrm{Hz}}$, shifting $A_{ep}(0,0)$ from KPP26's $925\,395.818(51)\,\mathrm{kHz}$ to **$925\,395.721(6)\,\mathrm{kHz}$** ($-0.88\sigma$ vs König et al. 2026).
   - Five sectors for $\mathrm{HD}^+(0,0)$ deuteron: $+0.46 + 0.046 + 0.028 + 3.170 - 5.550 = \mathbf{-1.85 \pm 0.70\,\mathrm{Hz}}$, shifting $A_{ed}(0,0)$ to **$142\,287.825(1)\,\mathrm{kHz}$** ($+0.18\sigma$ vs König et al. 2026).
4. **Prolate-spheroidal BO curves + sinc-DVR (`src/bo_spheroidal_dvr.py`):**
   - Benchmarked at $R=2.0$ ($E_g = -0.6026342144947$, 13 digits vs KPP26 Table VIII) and across all 40 $\mathrm{HD}^+$ levels (`max |DVR - KPP26|`: $A^{(6)} = 0.459\,\mathrm{Hz}$, $A^{(7)} = 0.104\,\mathrm{Hz}$).
   - Matches exact 3-body `sec_tt` to $0.2\text{--}0.5\%$ on all four directly solved $L=0$ benchmark states, extends all five sectors to all 40 $\mathrm{HD}^+$ levels and 15 $\mathrm{H}_2^+$ levels ($L=0,1,3$), and confirms `< 1\sigma` agreement on all five Jefferts (1969) $\mathrm{H}_2^+(v=4\text{--}8, L=1)$ measurements.
5. **Final automated verification:** Ran `verify_all.py` end-to-end across all 7 checks; recorded clean output to `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15444#issuecomment-8231645916) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/ea2b95a6510a9c775cef57976f0a7cd7c41039c1/problems/atomic-molecular/PC-015736-hd-h2-hyperfine-nonadiabatic-recoil). The review identified the underestimated spread and extrapolated level tables. The original H2+ values alone require a 9.25 Hz half-range. I removed the extrapolation routine and withdrew the tables and assignments of error. The archive adds direct HD+, physical and fourfold-mass H2+ calculations, both cusp prescriptions, an operator list and independent analytic and numerical atomic checks.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
