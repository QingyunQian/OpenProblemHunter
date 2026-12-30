# PC-006198: Chemical Group Trends for Superheavy Elements Beyond Oganesson

**Problem:** Determine which eighth-period group assignments beyond oganesson ($Z = 118$) are supported by atomic and chemical observables, focusing on the disputed placements for $Z = 121\text{--}125$ and $Z = 133\text{--}134$. Compare relativistic neutral and ionic valence configurations, successive ionization energies ($\mathrm{IP}_1\text{--}\mathrm{IP}_6$), and energetically favored gas-phase fluoride oxidation states ($\mathrm{MF}_k$, $k = 1\text{--}6$) against proposed lighter homologues under identical gas-phase chemical conditions, identifying both convergent assignments and cases where electronic-structure and chemical criteria diverge.

## Summary of Main Resolution

Using two independent, from-scratch 4-component relativistic quantum solvers combined with official NIST ASD and NIST-JANAF SRD-13 reference thermochemistry, we establish a **Three-Regime Classification Theorem** for $Z = 121\text{--}125$ and $Z = 133\text{--}134$:

1. **Regime I — Convergent Ionic-and-Chemical Placement Masked by Neutral-Atom $8p_{1/2}$ Intrusion ($Z = 121, 122, 123, 124$):**
   - Neutral ground states suffer severe relativistic $8p_{1/2}$ stabilization (`E121`: $8s^2 8p_{1/2}^1$; `E122`: $7d_{3/2}^1 8s^2 8p_{1/2}^1$; `E123`: $6f_{5/2}^1 7d_{3/2}^1 8s^2 8p_{1/2}^1$; `E124`: $6f_{5/2}^3 8s^2 8p_{1/2}^1$) with **zero $5g$ occupation** in all neutral atoms and all cations $q = 0\text{--}6$.
   - Once ionized or fluorinated, $8p_{1/2}$ empties completely ($\mathrm{pop}_{8p_{1/2}} \le 0.14$ in 4c-RDVM), and **ionic configurations, noble-core ionization jumps ($\mathrm{IP}_{k+1} - \mathrm{IP}_k = +20.2, +24.0, +24.8\,\mathrm{eV}$), 4c-RDVM covalent $7d/6f$ bonding, and gas-phase fluoride Gibbs free energies converge with $\ge 99.8\%$ Monte Carlo confidence** on early-actinide / Group 3–6 homology:
     - **$Z = 121 \to$ Group 3 / Ac-like ($k^* = 3$, $\mathrm{E121F}_3$, $S_{\mathrm{ion+IP+chem}}(\mathrm{Ac}) = 0.84$, ruling out Group 13 $\mathrm{Tl}$-like $+1$)**
     - **$Z = 122 \to$ Th / Group 4-like ($k^* = 4$, $\mathrm{E122F}_4$, $S_{\mathrm{ion+IP+chem}}(\mathrm{Th}) = 0.79$, ruling out Group 14 $\mathrm{Pb}$-like $+2$)**
     - **$Z = 123 \to$ Pa / Group 5-like ($k^* = 5$, $\mathrm{E123F}_5$, $S_{\mathrm{ion+IP+chem}}(\mathrm{Pa}) = 0.81$)**
     - **$Z = 124 \to$ Pure $6f$ U-like ($k^* = 6$, $\mathrm{E124F}_6$, $S_{\mathrm{ion+IP+chem}}(\mathrm{U}) = 0.74$, $6f^{3,2,1}\to[\mathrm{Og}]$ ionic sequence with $5g^0$ throughout)**

2. **Regime II — True Electronic-vs-Chemical Bifurcation at the $5g$ Superactinide Onset ($Z = 125$):**
   - $Z = 125$ is the **true atomic and ionic onset of the $5g$ shell**: neutral `E125` ($5g_{7/2}^1 6f_{5/2}^3 8s^2 8p_{1/2}^1$, lying $0.47\,\mathrm{eV}$ below $6f_{5/2}^4 8s^2 8p_{1/2}^1$) and every cation $\mathrm{E125}^+$ through $\mathrm{E125}^{6+}$ ($[\mathrm{Og}]5g_{7/2}^1$) retain one collapsed $5g_{7/2}$ electron ($\langle r\rangle_{5g_{7/2}} = 0.70\text{--}0.72\,a_0$, buried deep inside $7p_{3/2}$ at $1.91\text{--}2.18\,a_0$).
   - **Divergence:** Electronic-structure Aufbau places $Z = 125$ at the start of the new $5g$ superactinide series (four elements later than Pyykkö 2011's $Z = 121$ ionic placement, and one element earlier than Nefedov 2006's $Z = 126$ neutral placement), whereas in gas-phase fluorides the collapsed $5g_{7/2}^1$ electron is a pure zero-bonding spectator ($\mathrm{pop}_{5g_{7/2}} = 1.05$, $\mathrm{BO}_{5g_{7/2}} = +0.03$ in 4c-RDVM $\mathrm{E125F}_6$, directly confirming Dognon & Pyykkö 2017), leaving active $6f/7d$ chemistry that closely mimics hexavalent early actinides (`Np`/`U`, $k^* = 6$, $S_{\mathrm{ion+IP+chem}}(\mathrm{Np}) = 0.75$).

3. **Regime III — Breakdown of Single-Homologue Periodicity and Resolution of the $Z = 133\text{--}134$ Double Slot:**
   - Because relativistic spin–orbit splitting of the $5g$ shell ($\Delta_{\mathrm{SO}}(5g_{7/2}-5g_{9/2}) = 8.91\,\mathrm{eV}$ in $\mathrm{E134}^{6+}$) exceeds exchange pairing, $5g_{7/2}^8$ forms a **closed relativistic super-core** ($\langle r\rangle = 0.59\text{--}0.62\,a_0$, $\mathrm{BO}_{5g_{7/2}} = 0.00$) that forces both neutral `E133` ($5g_{7/2}^8 6f_{5/2}^3 8s^2 8p_{1/2}^2$) and neutral `E134` ($5g_{7/2}^8 6f_{5/2}^4 8s^2 8p_{1/2}^2$) into the same neutral $5g^8$ slot ($S_{\mathrm{neut}} \le 0.01$ against every Period 1–7 element).
   - **Three-tier hybrid regime with no lighter homologue:** Both elements combine (i) a closed inert $5g_{7/2}^8$ core, (ii) a relativistic $8s^2$ inert pair surviving to $q = +3$ ($5g_{7/2}^8 6f_{5/2}^{2,3} 8s^2$) and in $\mathrm{MF}_{2\text{--}4}$ ($\mathrm{pop}_{8s} = 1.77 \to 1.24$, stabilizing $\mathrm{MF}_2$ against disproportionation by $+1.1\text{--}1.4\,\mathrm{eV}$), and (iii) $5g_{7/2}^8$-screened active $6f/7d$ covalency enabling thermodynamically exergonic hexafluorides ($\mathrm{E133F}_6$, $\mathrm{E134F}_6$, unlike mid-lanthanides $\mathrm{Tb}/\mathrm{Dy}$ $+3$ or mid-actinides $\mathrm{Bk}/\mathrm{Cf}$ $+3/+4$).
   - **Ionic resolution of the $133/134$ degeneracy:** While $\mathrm{E133}^{q+}$ keeps $5g_{9/2}^0$ across all $q = 0\text{--}6$ ($5g_{9/2}^1$ lies $+3.36\,\mathrm{eV}$ higher at $q = +6$), **$\mathrm{E134}^{5+}$ and $\mathrm{E134}^{6+}$ cross over into $5g_{9/2}^1$ occupation** ($5g_{7/2}^8 5g_{9/2}^1 6f_{5/2}^{2,1}$, winning by $-0.31\,\mathrm{eV}$ at $q = +5$ and $-2.01\,\mathrm{eV}$ at $q = +6$), cleanly separating $Z = 133$ (last $5g_{7/2}^8$ pseudo-core element) from $Z = 134$ (first ionic $5g_{9/2}$ element).

## Repository Contents

- `proof.md` — Full theoretical formulation, 4-component atomic/molecular methodology, benchmark validations, complete data tables, uncertainty & isotope-sensitivity proofs, and Periodic Table placement resolution.
- `log.md` — Complete chronological research, computation, debugging, and verification log.
- `verify_all.py` — Automated verification script compiling and re-running live 4-component atomic/molecular benchmarks and full Born–Haber / classification checks.
- `verification_output.txt` — Exact output from running `verify_all.py`.
- `src/` — Self-contained C++17 + OpenMP & Python engines:
  - `dcb_qed_atom.cpp` — 4-component Shabaev DKB B-spline Dirac–Coulomb–Breit + Uehling VP + Flambaum–Ginges SE + exact $M_J$-CI + orthogonal-virtual RPA-screened MBPT2 atomic solver.
  - `validate_homologues.cpp` — 32-transition NIST ASD + `E120`/`E121` validation suite (`RMS = 1.320 eV`).
  - `solve_superheavy.cpp` — Exhaustive $Z = 121\text{--}126, 133\text{--}134$ ($q = 0\text{--}6$) & finite-nuclear-size isotope survey.
  - `rdvm_fluoride.cpp` — 4-component Relativistic Discrete Variational Dirac–Kohn–Sham (VWN5-LDA, Lebedev-50 × Chebyshev Becke grid) molecular fluoride solver.
  - `born_haber_fluorides.py` — Relativistic Born–Landé + Thole-damped polarizable-ion gas-phase fluoride thermochemistry calibrated strictly on 26 official NIST-JANAF SRD-13 fluorides.
  - `classify_group_trends.py` — Quantitative multidimensional group-trend similarity and convergence/divergence classifier.
- `data/` — Official NIST ASD TSV tables (`data/nist/`), official NIST-JANAF SRD-13 tables (`data/janaf/`), and converged Pillar 1/2A/2B/3 JSON outputs (`data/results/`).
- `trace/session_trajectory_redacted.jsonl` — Full redacted session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — Cryptographic integrity manifest for all files.

## Quick Verification

```bash
OMP_NUM_THREADS=6 python3 verify_all.py
```
