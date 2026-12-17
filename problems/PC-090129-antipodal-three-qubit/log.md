# Work Log — PC-90129 (Antipodal Spectra for Three-Qubit Unitaries)

## Phase 1 — Primary Literature Audit & Initial Numerical Survey (Sprint 1)
- Opened and audited C.-G. Kang & H. Oh (`arXiv:2611.37362`), M. Ma (`giugame/qmiep-unitaries` commit `fcc740455176377b66c8f41c4eb807994668d25a`, `paper/main.tex`), X. Zhang & Z. Cui (`DelicateNorman/pc-open-questions-20261216` commit `82fc90862f9b01714fe7789d776e5d98a449a8ae`), and M. Farber & D. Schütz (`arXiv:math/0609140`, Geom. Dedicata 125 (2007), Theorem 1).
- Ran >2,000 adversarial, Haar, flat/Hadamard, Sinkhorn, $O(8)$, $\mathrm{USp}(8)$, and quantum-gate numerical tests; $P_{\max}$ achieved 100% solvability to $< 10^{-32}$ with 0 counterexamples.
- Proved Theorems 4, 5, and Part 1 of Theorem 6 ($U(3)\oplus U(5)$ at $P_{\max}$, nuclear-norm transversal inequality resolving Ma Remark 3.2 at $N = 3$, and generic $H_1(X;\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$ via 3-bundle loops).

## Phase 2 — Deep Sprint A (Real-Form Lie Groups, $U(1)\oplus U(7)$, Balanced-4 Loops, & Blaschke Disks)
- Proved **Theorem 1**: complete constructive solvability of both $\mathrm{USp}(8)$ and $G_{+1} \cong O(8)$ via structure-preserving SVD + anti-unitary purely-imaginary trace symmetry + 4-step IVT path, with certified regular 64D high-cut-energy open neighborhoods ($E > 1.5$).
- Proved **Theorem 9**: exact 2-cycle swap reduction of $U(1)\oplus U(7)$ to $|q_3(D_6 M_6)| = |b^\top D_6 c|$ on provably connected $X_6/S^1$ with exact rank-1 orthogonal unitary-completion splitting $U_6^\pm$.
- Proved **Theorem 10**: Balanced-$4$ Loop Theorem on $Y \to M_\ell$ bypassing Sprint 1's avoided-crossing barrier, $w_1(Y/\sigma)^2 = 0$, and Dual Diophantine Lock $8(w\cdot n) = 3\sum n_j$.
- Proved **Theorem 7**: SymPy-certified 2-pole Blaschke holomorphic disks in $X_{\mathbb{C}}$, universal $a_1+a_2+a_3 > a_7$ and $a_4+a_5+a_6 > a_8$, eliminating $7/8$ of $(3,0^7)$ when $w \ge 0$.

## Phase 3 — Deep Sprint B (Flat / Hadamard Unitaries, Certified $E = 4$ Balls, & H4 Refutation)
- Proved **Theorem 6 (Part 2–3)**: rigorous singular homology $\iota_* : H_1(X_{\mathbf{1}};\mathbb{Z}) \xrightarrow{\sim} \mathbb{Z}^8$ via $(3,3)$ quadratic cone surgery (link $S^2\times S^2$), $2+6$ elimination of $(3,0^7)$ and $(2,1,0^6)$ on all flat unitaries, 3+2 Circle Lemma, Isosceles Linear Bound, and exact rational $S_5$-irrep affine Gram segment.
- Proved **Theorem 2**: 10-line pure Ramsey $K_5$ proof of fixed-$P=I$ solvability for all real $8\times 8$ Hadamard matrices at every $P \in S_8$, plus Paley skew-Hadamard $5/4$ open neighborhood.
- Proved **Theorem 3**: closed-form universal solvability of all generalized Diță / block-mixed flat-$4\times 4$ unitaries $(U_2\otimes I_4)(A_{\mathrm{flat}}\oplus B_{\mathrm{flat}})$ across all 24 $Q \in S_4$, certifying explicit Ma Lemma 4.6 operator-norm balls at $E = 4$ around $\mathrm{QFT}_8$ ($\delta = 1/2100$) and non-symmetric $U_{\mathrm{ns}} \notin \mathrm{Mon}(\mathrm{SymU}(8))$ ($\delta = 1/200$, $s_4 = 0.6800$).
- Proved **Theorem 8**: exact closed-form analytical refutation of Hypothesis H4 via $U_{\mathrm{H4}} = V_7(4/7)\oplus 1$ and integer König–Egerváry dual certificate ($84^2 = 7056 > 6864 = 16\cdot 429$).
- Checked Physics Commons Issue #2013 to ensure exact attribution and highlight all strictly new theorems beyond #2013.

## Phase 4 — Unified Standalone Packaging & Final Verification
- Consolidated all 10 theorem checks into standalone `verify_all.py`, verified exit code 0 with exact Ma $4+4$ cut energies, merged and audited 0-leak trajectories across all sprints.
