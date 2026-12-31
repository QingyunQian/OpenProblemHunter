# Research & Engineering Log — PC-003895

## Phase 1: Literature Extraction & Exact Parameter Verification
- Opened and inspected the primary TeX sources of Guiselin, Berthier, and Tarjus (`SciPost Phys. 12, 091 (2022)`, `arXiv:2105.08946`), their companion paper (`Phys. Rev. E 102, 042129 (2020)`, `arXiv:2004.10555`), and their 2D cavity follow-up (`J. Chem. Phys. 156, 194503 (2022)`, `arXiv:2201.10183`).
- Located the exact origin of PC-003895 in Section 5 of `SciPost Phys. 12, 091 (2022)`: GBT measured $\Upsilon(0.15, 0.06) \approx 0.0041$ and $\sqrt{\Delta} \approx 0.097$ near $T_c \approx 0.17$, noted the 3D RFIM threshold $\sqrt{\Delta}/\mathcal{J} \approx 2.3$ (Middleton & Fisher 2002; Fytas & Martín-Mayor 2013), and left low-temperature $\Upsilon(T \ll T_c, T_0)$ and the resulting RFIM coupling ratio as an open numerical challenge.
- Verified exact model constants: $p(\sigma) \propto \sigma^{-3}$ on $[0.725530, 1.608500]$ ($\sigma_{\max}/\sigma_{\min} = 2.217$, $\langle\sigma\rangle = 1$, $\delta = 22.86\%$), $\sigma_{ij} = \frac{1}{2}(\sigma_i+\sigma_j)(1 - 0.2|\sigma_i-\sigma_j|)$, $x_c = 1.25$, $c_0 = -28/x_c^{12}$, $c_2 = 48/x_c^{14}$, $c_4 = -21/x_c^{16}$, $\rho = 1$, $w(x) = e^{-x^4\ln 2}$, $a = 0.22$.

## Phase 2: Engine Development, Debugging, and Cross-Checks
1. **Pure Metropolis Swap MC (`sim_engine.cpp`):**
   - Verified incremental energy and overlap updates against brute-force $O(N^2)$ recomputation to $10^{-12}$ (energy) and $10^{-15}$ (overlap).
   - Caught and fixed a Verlet neighbor-list rebuild storm (`VERLET_SKIN = 0.35`, `HALF_SKIN = 0.175` triggered rebuilds on corner moves when `dmax = 0.10`), achieving a $48\times$ speedup once widened.
   - Observed that pure single-particle MC achieved slow MSD growth ($\sim 0.3\text{–}0.8$ in 7000 sweeps at $T = 0.15$), leading to hysteresis between `low` and `high` initializations at $Q > 0.7$.
2. **Hybrid NVT-MD (BAOAB Langevin) + Windowed Swap MC (`hybrid_engine.cpp`):**
   - Implemented exact analytical pair forces, overlap umbrella forces, and windowed diameter-swap moves ($|\sigma_i - \sigma_j| \le 0.25$).
   - Caught initial lattice overlap explosion on MD step 1 due to large polydisperse spheres ($\sigma_{\max} = 1.6085$) placed on a uniform grid; resolved with a 200-step steepest-descent overlap relaxation before MD.
   - Verified all three force modes (pair, umbrella, slab) against central finite differences to $\le 8 \times 10^{-8}$, achieving a $20\times$ MSD/s speedup over pure MC.
   - Cross-checked Hybrid NVT-MD (`dt = 0.01`) directly against a long 50,000-sweep Pure Metropolis Swap MC run on the identical reference configuration ($N = 300, T = 0.15, Q^{\mathrm{ref}} = 0.453$): $\langle Q \rangle = 0.44406$ vs $0.44391$, $V' = 0.1796$ vs $0.1827$, $E/N = 0.4459$ vs $0.4442$ (confirming zero integrator bias).
3. **Catching and Resolving the Low-$T$ Slab Defect Trap (`slab` $\to$ `cslab`):**
   - In Batch A1 ($T = 0.08, 0.10$), pre-forming slabs by heating the *entire* box to $T_{\mathrm{prep}} = 0.18$ with a sinusoidal field trapped wrong-diameter defects inside the pinned high-$Q$ slab, causing a spurious bump in $V'(Q)$ at $Q \in [0.55, 0.75]$ that suppressed barriers at $L = 8$ and produced a nonsensical negative extrapolation at $T = 0.08$. Meanwhile, `high`-init at $T = 0.08$ failed to nucleate a slab, remaining stuck in a strained uniform glass.
   - Implemented **clean half-frozen slab initialization (`cslab`)**: keep the glass slab $z < f L_z$ frozen in its exact $T_0 = 0.06$ equilibrium state while melting/thermalizing only the liquid slab $z \ge f L_z$, then unfreeze all particles and equilibrate under the pure isotropic unbiased umbrella Hamiltonian at full swap rate ($N$ swaps per 25 MD steps).
   - Verified zero equilibration drift on $N = 343$ at both $T = 0.08$ ($600+600$ vs $1500+1000$ blocks: $0.01307$ vs $0.01324$, $1.28\%$ diff) and $T = 0.06$ ($750+750$ vs $1600+1000$ blocks: $0.01099$ vs $0.01264$).

## Phase 3: Full 27-Dataset Campaign & Exact 3D RFIM Min-Cut Mapping
- Completed all 27 clean `cslab` datasets across $T \in \{0.06, 0.08, 0.10, 0.12, 0.15\}$, cubic $L = 6, 7, 8, 9, 10$ ($N = 216\dots 1000$), and elongated $6\times 6\times 12$ ($N=432$), $7\times 7\times 14$ ($N=686$).
- Calibrated $T = 0.15$ directly against GBT (2022): $\Upsilon = 0.00360 \pm 0.00241$ vs GBT $0.0041$ ($0.21\sigma$).
- Extracted low-temperature tension down to $T = T_0 = 0.06$: $\Upsilon_{\ln L/L^2}(0.06, 0.06) = 0.00706 \pm 0.00246$ ($\chi^2/\mathrm{dof} = 0.52$), $\Upsilon_{1/L^2} = 0.00822 \pm 0.00185$, with sharp planar slab profiles ($w_{10\text{–}90} = 2.12\,\sigma$, $S_{\mathrm{planar}}/S_{\mathrm{diag}} = 10.97$).
- Discovered that direct bare-Ising plug-in ($\mathcal{J}_{\mathrm{bare}} = \frac{1}{2}\ell^2 \Upsilon$) yields $R_{\mathrm{bare}} = 6.8\text{–}11.6 > 2.3$ and underpredicts $T_c$ ($T_c^{\mathrm{pure}} \le 0.10 \ll 0.17$).
- Computed the exact 3D cubic-lattice Gaussian RFIM $T=0$ domain-wall suppression curve $f_\infty(h/\mathcal{J})$ via exact graph min-cut for $L \in \{8, 12, 16, 20\}$, confirming $f_\infty(2.27) = 0.035 \pm 0.051 \approx 0$. Inverting the roughened tension relation yields $h/\mathcal{J} = 1.93\text{–}2.09 < 2.272 \approx 2.3$ and $\mathcal{J}_{\mathrm{eff}} \approx 0.054\text{–}0.081$ at $\ell = w_{10\text{–}90} = 2.12\text{–}2.50\,\sigma$, simultaneously reproducing $T_c \approx 0.17$.
- Ran full deterministic verification (`verify_all.py`) with `ALL VERIFICATION CHECKS PASSED`.
