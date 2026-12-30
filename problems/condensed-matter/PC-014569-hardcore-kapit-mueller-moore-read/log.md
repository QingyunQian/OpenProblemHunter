# Research and Verification Log — PC-014569

1. **Literature Verification & Model Setup**
   - Retrieved and verified the five primary sources directly from arXiv (`1005.3282`, `1109.4561`, `1309.4106`, `2011.02477`, `2609.25585`).
   - Implemented the exact magnetic-lattice-summed torus-periodized Kapit–Mueller Hamiltonian $H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y)$ in the periodic Bloch–Peierls gauge. Verified Hermiticity ($< 2 \times 10^{-16}$), exact lowest-band flatness ($< 10^{-15}$ with and without twists), single-particle Chern number $C = +1.000000$, magnetic translation commutation ($< 2 \times 10^{-15}$), and large-gauge periodicity ($< 6 \times 10^{-16}$) across $\phi \in \{1/6, 1/5, 1/4, 1/3, 2/5, 1/2\}$.
   - Verified exact $\Delta_{\mathrm{band}} = 0.611421$ at $6 \times 6, \phi = 1/6$ matching `arXiv:2609.25585` ($U/J = 0.01 \iff U/\Delta_{\mathrm{band}} = 0.0164$), and extracted exact Moore–Read momentum sectors directly from LLL-projected $H_{3\mathrm{b}}$ zero modes ($E < 10^{-17}$).

2. **Exact Two-Body Feshbach Screening & Three-Body Induced Shift $\Delta w_3^{\mathrm{eff}}$**
   - Proved Theorem 1 (exact Feshbach projection of $U = \infty$ yielding finite $\bar{v}_0^{\mathrm{eff}}(\phi)$ and exact $m \ge 2$ zero modes, plus exact bosonic symmetric-space trace identity $\overline{E}_3^{\mathrm{LLL}}(V_{2\mathrm{b}}) \equiv 3\,\overline{E}_2^{\mathrm{LLL}}(V_{2\mathrm{b}})$).
   - Measured $\bar{v}_0^{\mathrm{eff}}/\Delta_{\mathrm{band}}$ increasing monotonically from $0.2243$ ($\phi = 1/6$) to $0.3775$ ($\phi = 1/2$).
   - Computed exact full-sector $N = 2$ ($D_2 = 21$) and $N = 3$ ($D_3 = 56$) LLL manifolds at $\phi = 1/6$, discovering that pure hard-core ($V = 0$) and strong dipolar ($V_{\mathrm{dip}} = 6.0$) interactions produce **attractive** induced three-body shifts ($\Delta w_3^{\mathrm{eff}} = -0.00246$ and $-0.00622$), whereas attractive $V_1 < 0$ + repulsive $(V_2, V_3) > 0$ flips $\Delta w_3^{\mathrm{eff}}$ strongly **repulsive** ($+0.01413$ at $(-0.80, 1.00, 1.00)$ and $+0.02008$ at $(-0.85, 1.05, 1.05)$) while keeping $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} \in [0.355, 0.386]$ and $E_{21}^{(2)} \approx 0.36\,\Delta_{\mathrm{band}}$.

3. **C++17+OpenMP Exact Diagonalization Engine & Cross-Validation**
   - Built magnetic-translation bitmask hard-core and packed soft-core C++17+OpenMP Lanczos engines (`km_hc_scan`, `km_hc_cert`, `km_overlap`, `km_overlap_p15`, `km_soft_path`).
   - Cross-validated against independent brute-force full-Fock-space diagonalization on interacting $4 \times 2$ ($N = 4$) and $3 \times 3$ ($N = 3$) tori to $< 10^{-11}$, and unit-tested the topological certifier on the exact $\nu = 1/2$ hard-core Laughlin state ($4 \times 4, N = 4$: exact zero modes, $N_A = 2$ PES rank $20$, $C_{\mathrm{tot}} = +1.000000$).

4. **Discovery and Five-Diagnostic Topological Certification ($\phi = 1/6$ and $\phi = 1/5$)**
   - Reproduced `arXiv:2609.25585` pure-$U$ level crossing at $U/\Delta_{\mathrm{band}} \simeq 1.65$ in unrestricted $n_{\max} = 6$ ($\dim = 124{,}950$).
   - Mapped the hard-core $(V_1, V_2, V_3, V_{\mathrm{dip}})$ phase diagram at $\phi = 1/6$ ($6 \times 6$, all 36 sectors), identifying the broad Moore–Read phase window ($r = 0.2405$ at $(-0.80, 1.00, 1.00)$, sharpening to $r = 0.0319$ at $(-0.80, 1.20, 1.20)$).
   - Certified $(-0.80, 1.00, 1.00)$ via all five diagnostics: exact spectral flow ($\Delta_{\min}(\theta_x) = 0.0364$), quantized Many-Body Chern number $C_{\mathrm{tot}} = +3.000000$ (proven strictly non-Abelian by Theorem 2), featureless liquid $S(\mathbf{q}) \le 1.325$, conditional LLL overlap $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.930$ with exact $N_A = 3$ PES count $38$ ($\Delta\xi_{38} = 3.257$) and full unprojected $N_A = 2$ PES count $21$ ($\Delta\xi_{21} = 0.560$), and an exact zero-gap-closing $n_{\max} = 2$ adiabatic continuity path from the exact $E = 0$ Moore–Read parent state to hard-core $U = \infty$ ($\Delta_3 \ge 0.0121$ everywhere).
   - Exposed strong repulsive dipolar $V_{\mathrm{dip}} = 6.0$ as a non-Moore–Read band-collapsed state ($w_{\mathrm{LLL}} = 0.084$, $\mathcal{O}_{\mathrm{MR}}(0,0) = 0.000000$, $\Delta\xi_{38} = 0.555$).
   - Extended full topological certification to a second flux density $\phi = 1/5$ ($5 \times 6$, $N = 6$) at $(-0.60, 0.90, 0.60)$: $C(0,0)_{d=2} = +2.000000, C(0,3)_{d=1} = +1.000000 \implies C_{\mathrm{tot}} = +3.000000$, $S(\mathbf{q}) \le 1.161$, $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.925$, $\Delta\xi_{38} = 2.969$.

5. **High-Flux Breakdown ($\phi = 1/3, 1/2$) & Unified Verification Replay**
   - At $N = 8, \phi = 1/3$ ($6 \times 4$), exposed $(-0.80, 1.20, 0.60)$ (despite exact $(0,0)^3$ degeneracy $r = 0.769$) as a period-3 stripe CDW impostor ($S(4,0) = 5.170, C_{\mathrm{tot}} = 0.000000$); verified gapless collapse ($r > 60$) upon melting the stripe with $V_3 > |V_1|$. Verified absence of isolated Moore–Read order at $\phi = 1/2$ ($N = 8, 4 \times 4$; $N = 10, 4 \times 5$).
   - Packaged all six C++17+OpenMP engines and Theorem 2 verifier into the zero-dependency `verify_all.py` suite (Suites 1–7) and executed an end-to-end replay, archiving unedited output in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14423#issuecomment-8212802495) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/e2ffa307ece47b6edf9238a4b3ca61e167e71611/problems/condensed-matter/PC-014569-hardcore-kapit-mueller-moore-read). The old representative-sector calculation missed multiplicities. The new grid driver uses the same C++ solver with every sector and four levels requested per sector. It supersedes the parameter-window claims and includes the 4 × 5 and flux 1/3 checks.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
