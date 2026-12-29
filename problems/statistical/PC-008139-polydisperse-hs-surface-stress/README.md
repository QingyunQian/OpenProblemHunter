# PC-008139: What Drives the Surface-Stress Sign Change at a Polydisperse Hard-Sphere Interface?

**Contributor**: Qingyun Qian (`QingyunQian`, The Hong Kong University of Science and Technology (Guangzhou))

## Summary of Result

Along the equilibrium freezing line of 3D polydisperse hard spheres (Gaussian parent fluid distribution of polydispersity $p = \mathrm{std}(\sigma)/\bar\sigma$), the compressive-to-tensile sign change of the planar `(100)` (`FCC_a`) surface stress $f_{xx}(p) = \gamma_{100}(p) + \left.\partial\gamma_{100}/\partial u_{xx}\right|_{u=0}(p)$ is driven **overwhelmingly ($\sim 95\text{--}100\%$)** by the strain derivative $\left.\partial\gamma_{100}/\partial u_{xx}\right|_{u=0}(p)$ becoming much less negative, while the unstrained interfacial free energy $\gamma_{100}(p)$ stays nearly invariant across the sign change.

Two completely independent first-principles methods agree quantitatively:

| Method | Interval | $\Delta f_{xx}$ | $\Delta\gamma_{100}$ | Share from $\Delta\gamma_{100}$ | $\Delta(\partial\gamma_{100}/\partial u_{xx})|_0$ | Share from $\Delta(\partial\gamma/\partial u_{xx})|_0$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **3D WBII FMT-DFT** (`src/fmt3d_wb2_prim.cpp`) | $p: 0.00 \to 0.06$ | $+0.5713$ | $-0.0203$ | **$-3.6\%$** | $+0.5916$ | **$+103.6\%$** |
| **3D WBII FMT-DFT** (`src/fmt3d_wb2_prim.cpp`) | $p: 0.00 \to 0.10$ | $+0.7025$ | $-0.0139$ | **$-2.0\%$** | $+0.7165$ | **$+102.0\%$** |
| **3D SGC Mold Integration MC + EDMC** (Prot. A: 3-radius fit, scaled $r_w^o$) | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.017 \pm 0.017$ | **$+4.9\% \pm 5.0\%$** | $+0.319 \pm 0.043$ | **$+95.1\% \pm 5.0\%$** |
| **3D SGC Mold Integration MC + EDMC** (Prot. B: 58k $r_w=0.34$ + pooled slope) | $p: 0.00 \to 0.06$ | $+0.335 \pm 0.040$ | $+0.004 \pm 0.015$ | **$+1.1\% \pm 4.4\%$** | $+0.331 \pm 0.043$ | **$+98.9\% \pm 4.4\%$** |
| **3D SGC Mold Integration MC + EDMC** (Full freezing line, Prot. A / B) | $p: 0.00 \to 0.14$ | $+0.672 \pm 0.041$ | $+0.026(17)$ / $+0.011(16)$ | **$+1.6\text{--}3.9\%$** | $+0.646(45)$ / $+0.661(44)$ | **$+96.1\text{--}98.4\%$** |

Exact thermodynamic theory (**Semi-Grand Envelope / Hellmann–Feynman Theorem**) proves that linear strain-induced size adaptation contributes **identically zero** to $\left.\partial\gamma_{100}/\partial u_{xx}\right|_{u=0}$ (softening only the second-order surface elastic modulus $\partial^2\gamma/\partial u_{xx}^2$). Exact species-resolved and $z$-layer-resolved Noether stress decompositions identify the static microscopic driver: bulk crystal fractionation selects larger spheres ($\bar\sigma_c(p) > \bar\sigma_f$) and dilates the FCC lattice constant $a^*(p)$, placing the compositionally graded outer crystal layers under built-in in-plane tensile coherency mismatch (flipping even the fluid-mean species $\sigma = 1.000$ from compressive to strongly tensile) while polydispersity smears the fluid-side commensurate compressive layering peak.

## Contents

- [proof.md](proof.md): Complete analytical derivation (Shuttleworth relation, Semi-Grand Envelope Theorem, Noether stress decompositions), full quantitative tables for both 3D WBII FMT-DFT and 3D SGC Mold Integration MC, microscopic species/layer mechanism, and verified references.
- [verify_all.py](verify_all.py): Self-contained independent verification suite (requires Python 3 + `numpy` and a C++17 compiler `clang++` or `g++`; runs in `< 5 s`).
- [verification_output.txt](verification_output.txt): Recorded output of `python3 -B verify_all.py`.
- [src/fmt3d_wb2_prim.cpp](src/fmt3d_wb2_prim.cpp): Standalone portable C++17 (+ optional OpenMP) 3D multi-component White Bear Mark II tensorial FMT-DFT solver with exact analytical Noether stress tensor and `--selftest`.
- [src/mold_sgc_mc.cpp](src/mold_sgc_mc.cpp): Standalone portable C++17 (+ optional OpenMP) 3D semi-grand-canonical hard-sphere Mold Integration Monte Carlo engine.
- [log.md](log.md): Chronological research log documenting dead ends, numerical discoveries, convergence checks, and fixes.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver session transcript.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksum manifest for all tracked files.

## Reproduction

```bash
# 1. Verify file integrity
shasum -a 256 -c SHA256SUMS

# 2. Run the full self-contained verification suite (compiles C++17 engines, runs --selftest,
#    verifies WBII bulk EOS vs Castagnede EDMC, Envelope Theorem, Method 1 & Method 2 audits)
python3 -B verify_all.py

# 3. Optional: compile full OpenMP C++17 solvers for independent slab / MC production reruns
g++ -O3 -std=c++17 -fopenmp src/fmt3d_wb2_prim.cpp -o fmt3d_wb2_prim
./fmt3d_wb2_prim --selftest
./fmt3d_wb2_prim --run 0.06 7 32 48 12 0 0 prof_p06.dat

g++ -O3 -std=c++17 -fopenmp src/mold_sgc_mc.cpp -o mold_sgc_mc
./mold_sgc_mc --ti 0.06 13.379294 0.964324 1.580999 1.580999 38.355884 -110.793913 5.728908 6 6 1296 0.34 7.5 18000 40000
```
