# Research & Verification Log — PC-90197

## Objective
Investigate Physics Commons open problem **PC-90197** (GitHub Issue `#2021`, Open Problems in Mechanics `EL01-R1`): whether a nonellipsoidal bounded, connected Lipschitz inclusion $\Omega \subset \mathbb{R}^3$ in an infinite homogeneous isotropic elastic solid can have uniform interior strain under a single constant eigenstress $S = a I + d\, e e^T$ ($|e|=1$, $d \ne 0$).

## Chronological Summary of Investigation

1. **Ground Truth & Literature Audit**
   - Fetched GitHub Issue `#2021` and all pinned proposer materials in `DelicateNorman/pc-open-questions-20261216` (`fields.md`, `local.md`, `shape.md`, `modes.md`, `ellipsoid.md`, `rotation.md`, `verify.py`, `kernel.py`, `probe.py`).
   - Downloaded and inspected primary references: Yuan–Huang–Wang (`arXiv:2203.00365v1`, §§2–3 and Appendix), Open Problems in Mechanics `EL01.json` (version 2.0, `EL01-R1`), Kang–Milton (`arXiv:math/0609374v1`, §§3–4), and Ammari et al. (`arXiv:0909.1969v1`, §§2–4).
   - Inspected the newly posted partial solution `#2398` (local $C^4$ stability near aligned spheroids and generic ellipsoids), confirming that **all global (non-local) rigidity questions** for general bounded connected Lipschitz inclusions remain open after `#2398`.

2. **Discovery 1 — Global Ellipsoid-Matched Rigidity for $t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$ (Theorem 1)**
   - Analyzed the real-space gradient of $W = P - t N$ and discovered the exact cancellation identity
     $$n \cdot \nabla K_W(z) - n_3 \partial_{z_3} K_N(z) = \frac{\big(3 z_3^2 + (2t - 1)|z|^2\big)(z \cdot n)}{8\pi |z|^5}.$$
   - Observed that Yuan–Huang–Wang Theorem 3.3 only detected the single point $t = \tfrac{1}{2}$ (with an extra Poisson-ratio constraint $\eta = 2$, $E \supset \Omega$, and same-sign stress eigenvalues), whereas the kernel maintains strict fixed sign a.e. on $\{z \cdot n > 0\}$ throughout the entire two-sided unbounded region $t \in (-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$ for **all** admissible $(\lambda, \mu)$.
   - Eliminated the $E \supset \Omega$ and center-matching assumptions via a minimal enclosing homothetic ellipsoid $E^* = x_0^* + s^* E \supset \overline{\Omega}$ and a Hahn–Banach + Carathéodory KKT normal-balancing lemma ($\sum_{k=1}^m \theta_k n(Q^{(k)}) = 0$), using global $C^{1,\gamma}(\mathbb{R}^3)$ continuity of $\nabla W_D, \partial_3 N_D$ to remove $C^1$ boundary regularity requirements.
   - Caught and rigorously documented a subtle distinction in the literature between matching $\varepsilon(u)$ (6 components) vs. matching $\nabla u$ (which fixes the 2 horizontal Eshelby rotation entries $\omega_{3j} = -\frac{d}{2\mu}\alpha_j$, as implicitly assumed in Yuan–Huang–Wang eqs. (7) and (63)).
   - Proved sharpness of $(-\infty, -1] \cup [\tfrac{1}{2}, +\infty)$ among all constant-coefficient combinations $(A n)\cdot \nabla K_W + (w\cdot n)\partial_3 K_N$.

3. **Discovery 2 — Exact Global Ellipsoidal Exterior Positivity, Virial Identity, and Variational Rigidity for ALL $t \notin (0, 1)$ (Theorem 2)**
   - Derived the global identity $2 P_D(x) = N_D(x) + x_3 \partial_3 N_D(x) - \partial_3 N_D^{(z)}(x)$ and applied it to the Ferrers–Dyson potentials of an arbitrary triaxial, arbitrarily tilted ellipsoid $E$, obtaining the manifestly positive integral representation for $P_E^{(e)}(x) - Q_{P^{(e)}, E}(x) > 0$ on $\mathbb{R}^3 \setminus \overline{E}$.
   - Discovered the one-line orthogonal-basis decomposition $N_E - P_E^{(e)} = P_E^{(e^{(1)})} + P_E^{(e^{(2)})}$, establishing $(N_E - P_E^{(e)})(x) > Q_{N-P^{(e)},E}(x)$ globally outside every ellipsoid, and hence $W_E > Q_{W,E}$ for all $t \le 0$ and $W_E < Q_{W,E}$ for all $t \ge 1$.
   - Proved a boundary-integral-free distributional virial identity $\int_\Omega W_\Omega = \frac{4}{5} c_\Omega |\Omega|$ for arbitrary bounded measurable sets, yielding an unconditional equal-volume energy comparison bound and global variational obstacle rigidity across the entire definite-sign regime $t \in (-\infty, 0] \cup [1, +\infty)$ (bridging the gap $(-1, 0]$ of Theorem 1 without requiring $\nabla \partial_3 N$ matching).

4. **Discovery 3 — Shifted-Axis Rotational Identity, Observable Field-Symmetry Rigidity, and Toroidal Obstructions (Theorem 3)**
   - Generalized `#2021` `rotation.md` to arbitrary shifted vertical axes $L_p = (x_1 - p_1)\partial_2 - (x_2 - p_2)\partial_1$ and arbitrary (non-axisymmetric) inclusions, deriving the exact quadratic identity in $p$ and optimizing over $p \in \mathbb{R}^2$ to obtain a universal global moment-Hessian-center inequality for all $t \notin (0, 1)$.
   - Deduced global axisymmetry under purely *observable* interior field symmetry ($H$ commuting with axial rotations—zero assumption on the unknown shape's second moments) and weakened `#2021`'s axis-intersection condition from open interior $\Omega$ to even a single boundary point in $\overline{\Omega}$.
   - Analyzed the remaining toroidal axisymmetric class ($\overline{\Omega} \cap \{r=0\} = \emptyset$): proved $C_0 = \frac{1+\alpha}{2} r_*^2 > 0$ unconditionally via the global maximum of $N_\Omega$; constructed explicit non-ellipsoidal bounded toroidal solutions to $\nabla(\partial_3 N_\Omega) = \text{const}$ via the classical Newtonian obstacle problem (and tested numerically via axisymmetric SOR + elliptic-integral ring quadrature); and proved exact thin-circular-torus exclusion at $O(1)$ for $t \ne \tfrac{1}{4}$ and at $O(1/R)$ for $t = \tfrac{1}{4}$ with exact cubic residual $W_1^{\mathrm{cub}} = -\frac{1}{192} u^3 + \frac{1}{64} u z^2$.

5. **Discovery 4 — Complementary Spectral Analysis (Theorem 4)**
   - Independently of `#2398`'s tridiagonal resolvent, derived an elementary 8-line Legendre-ODE Wronskian proof that the spheroidal second-order obstruction determinant satisfies $\Delta_L(c) > 0$ for all $c \in (0, \infty)$ and all $L \ge 3$ (prolate, spherical, and oblate).
   - Derived the projective pushforward $\Phi(\hat{p}) = f(A^T \hat{p})/(\hat{p}^T B \hat{p})^{j+1/2}$ to the physical frequency sphere, collapsing all ellipsoid kernel equations to a single weight and yielding the $t$-independent obstruction $\Pi_{\le j-1}(\hat{p}_3^3 \Phi) = 0$.

6. **Failed / Negative Dead Ends Recorded Honestly**
   - Checked whether $P_\Omega$ always attains its global maximum on $\overline{\Omega}$ (which would have ruled out fat axisymmetric tori for $t \le 0$): disproved via a thin cylindrical shell of height $H = 1$, where $P(0, 0) \approx 1.414 > P(1, 0) \approx 1.285$.
   - Checked whether $E \mapsto D^2 W_E$ is surjective onto all negative-definite symmetric matrices: ruled out by dimension count (ellipsoids up to scaling have dimension $5$, while symmetric negative-definite $3\times 3$ matrices have dimension $6$).
   - Checked whether the boundary-gradient sign kernel of Theorem 1 can be extended into $t \in (-1, \tfrac{1}{2})$ via general linear combinations $(An)\cdot \nabla K_W + (w\cdot n)\partial_3 K_N$: proved impossible (Lemma 2.2(2)).

7. **Final Verification Replay**
   - Built standalone script `verify_all.py` covering all 5 blocks (SymPy exact algebra, 50-digit `mpmath` Legendre Wronskian and determinant certification, 3D Gauss-Legendre volume quadrature checks on tilted triaxial ellipsoids, Fourier Plancherel validation, and negative controls).
   - Ran `python3 -I verify_all.py`: all assertions passed with exit code `0` in ~13 seconds; full output archived in `verification_output.txt`.
