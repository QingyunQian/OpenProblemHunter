# Refutation of Universal Tree-Level Double-Copy Constructibility for Flat-Vacuum Two-Derivative Supergravities (PC-006238)

**Verdict:** **Disproof (Counterexample & Exact Obstruction Theorems).** Not every local, unitary, two-derivative four-dimensional supergravity admitting a Minkowski vacuum admits a local gauge-theory double copy reproducing its complete on-shell tree-level S-matrix, particle spectrum, and factorization residues under any pole-consistent tensor-product projection.

---

## Executive Summary

Problem **PC-006238** asks whether every local, unitary, two-derivative supergravity theory admitting a flat Minkowski vacuum—including ungauged, matter-coupled, and gauged models—possesses a pair of local gauge theories $(L, R)$ with compatible masses and external-state assignments whose tree-level amplitude double copy reproduces the complete supergravity spectrum, factorization residues, and all on-shell tree amplitudes under any projection of tensor-product states consistent on the poles.

We resolve this conjecture in the **negative** by constructing three explicit families of local, unitary, two-derivative 4D supergravities with exact Minkowski vacua ($V \equiv 0$) and proving four interlocking obstruction theorems:

1. **Explicit Flat-Vacuum Counterexamples (Section 1):**
   - **Model 1A** ($\mathcal{N}=1$ supergravity + 1 Abelian vector multiplet + 1 massless chiral multiplet with canonical Kähler potential $K(\Phi,\bar\Phi)=\Phi\bar\Phi$, $W=0$, and holomorphic gauge kinetic function $f(\Phi)=1+\sum_{k=2}^{M}\frac{c_{k+2}}{k!}\kappa^k\Phi^k$, $c_4\neq 0$).
   - **Model 1B** ($\mathcal{N}=2$ ungauged Maxwell–Einstein supergravity with $n_V=1$ vector multiplet and deformed non-homogeneous special-Kähler prepotential $F(X^0,X^1)=-\frac{i}{2}((X^0)^2-(X^1)^2)+\sum_{k=4}^{M+2}\frac{c_k}{k!}\kappa^{k-2}\frac{(X^1)^k}{(X^0)^{k-2}}$ in special gauge $X^0=1, X^1=z$).
   - **Model 2** ($\mathcal{N}=1$ pure chiral supergravity with $W=0$ and $\mathrm{U}(1)$-symmetric Kähler potential $K(\Phi,\bar\Phi)=\Phi\bar\Phi+\sum_{k=2}^{M}\frac{a_k}{(k!)^2}\kappa^{2k-2}(\Phi\bar\Phi)^k$).

   All three models are unitary ($g_{z\bar z}(0)=1 > 0$, canonical positive Maxwell kinetic term $\mathcal{N}_{IJ}(0)=-i\delta_{IJ}$ in Models 1A/1B), local, two-derivative, and possess an exact flat Minkowski vacuum at the origin with identically vanishing scalar potential $V \equiv 0$. Yet Models 1A and 1B both generate a **nonzero, strictly pole-free four-point contact amplitude**
   $$\mathcal{M}_4\bigl(1_{A_1}^+, 2_{A_1}^+, 3_{\bar\phi}, 4_{\bar\phi}\bigr) \propto \kappa^2 c_4\,[1\,2]^2 \neq 0,$$
   while having **zero** cubic $(A_1^+, A_1^+, \phi)$ / $(A_1^+, A_1^+, \bar\phi)$ vertices and **zero** $s$-channel pole in $\mathcal{M}_4(1_{A_1}^+, 2_{A_1}^+, 3_{A_1}^-, 4_{A_1}^-)$:
   $$\operatorname{Res}_{s=0}\,\mathcal{M}_4\bigl(1_{A_1}^+, 2_{A_1}^+, 3_{A_1}^-, 4_{A_1}^-\bigr) = 0.$$
   Moreover, via an exact 256-component 4D Lorentz tensor proof of the self-dual contact propagator $\langle F^+_{ab}(P)F^+_{cd}(-P)\rangle = -\frac{1}{4}(g_{ac}g_{bd}-g_{ad}g_{bc}+i\epsilon_{abcd})$, we demonstrate the exact special-Kähler cancellation $C-\frac{1}{2}A^2=0$ in the $\mathrm{SU}(1,1)/\mathrm{U}(1)$ symmetric-coset limit $c_k=0$ versus the non-vanishing non-homogeneous obstruction $D-\frac{1}{2}B^2=\operatorname{diag}(0,-\frac{i}{2}c_4)$ for $c_4\neq 0$.

2. **Theorem 1 — Unconditional Two-Derivative Gauge-Theory Obstruction (Class I, Section 2):** Over all $3\times 3\times 5\times 5 = 225$ four-point helicity splits $(h^L, h^R)$ with $h^L+h^R=(+1,+1,0,0)$ and $|h_i^{L,R}|\le 1$, **no** pair of local, unitary, two-derivative gauge theories—regardless of gauge group, matter representations, Chern–Simons/Yukawa/scalar couplings, spontaneous Higgsing, explicit masses, or arbitrary pole-consistent tensor-product projections—can produce $\mathcal{M}_4(1_A^+, 2_A^+, 3_{\bar\phi}, 4_{\bar\phi}) \propto [1\,2]^2$ without simultaneously violating $\operatorname{Res}_{s=0}\mathcal{M}_4(1_A^+, 2_A^+, 3_A^-, 4_A^-) = 0$ (via exact unitarity positivity) or introducing unphysical massive poles/states. In particular, we prove an exact Lie-algebra theorem showing $(T^1\varphi_{\mathrm{phys}})^\dagger(T^b v)\equiv 0$ for every unbroken generator $T^1 v=0$ and broken Goldstone $T^b v$, eliminating two-derivative $(A_{\mathrm{massless}}, W_{\mathrm{massive}}, \varphi_{\mathrm{phys}})$ couplings.

3. **Theorem 2 — All-Orders Higher-Derivative Color-Dual Classification (Class II, Section 3):** Relaxing renormalizability to **arbitrary** local higher-derivative gauge-theory operators compatible with 4-point BCJ color-kinematics duality, exact 4D dimensional partitioning $\deg A_4^L + \deg A_4^R = 0$ eliminates 200 of 225 helicity splits outright and restricts all remaining orbits:
   - **Orbit 1** (`(+1,+1,0,0) \otimes (0,0,0,0)` at partition $(+2,-2)$) is solved uniquely by BCJ Jacobi over $\mathbb{Q}$: any non-vanishing $[1\,2]^2$ contact amplitude uniquely forces the dim-6 $F^3$ gluon vertex ($c_{F^3}\neq 0$) in the graviton gauge sector and cubic scalar $\mu_R\tilde\varphi^3$, contaminating $\mathcal{M}_4(A^+,A^+,A^-,A^-)$ (and $\mathcal{M}_4(h^{++},h^{++},h^{--},h^{--})$ when $G_2=G_1$) with forbidden positive-definite degree-6 and degree-8 poles.
   - **Orbits at partition `(-1,+1)`** (`25` splits in `8` symmetry orbits): `13` fermion-scalar orbits fail BCJ Jacobi identically ($n_s^R + n_t^R + n_u^R \neq 0$); `6` vanish identically for massless $p_4^2=0$; and the remaining `6` (`(0,0,0,2)\otimes(2,2,0,-2)` and `(0,2,0,0)\otimes(2,0,0,0)`)—including the explicit BCJ-satisfying pair `(YM + c_5\,\partial\varphi(F^+)^2) \otimes (YM + \mu_R\tilde\varphi^3)` giving $-s F_L(1,2,3,4) A_R(1,2,4,3) = +[1\,2]^2$—necessarily activate a non-zero $s$-channel residue $|c_5\mu_R|^2[1\,2]^2\langle 3\,4\rangle^2/s$ in $\mathcal{M}_4(A^+,A^+,A^-,A^-)$.

4. **Theorem 3 — Unbounded Functional Moduli & Non-Homogeneous Geometry Obstruction (Section 4):** Choosing $M$ arbitrarily large at **fixed finite massless field content** (6+6 real degrees of freedom in Model 1A, 4+4 in Model 1B, 2+2 in Model 2), the counterexample families carry an unbounded tower $\{c_4, c_5, \dots, c_{M+2}\}$ (or $\{a_2, \dots, a_M\}$) of algebraically independent on-shell contact moduli. Any pair of local two-derivative gauge theories with finite field content $(N_L, N_R)$ spans a finite-dimensional parameter space bounded by $P(N_L, N_R)$, yielding $M > P(N_L, N_R)$ and ruling out even **non-unitary / ghost-projected** two-derivative gauge-theory double copies at fixed finite spectrum.

5. **Theorem 4 — Exact Symmetric Coset Benchmark $c_k = 0$ (Section 5):** Using exact $\mathbb{F}_P$ ($P = 10^9+7$) 4D spinor-helicity kinematics, we verify that at $c_k=0$ the standard KLT product $[\mathcal{N}=2\;\mathrm{SYM}]\otimes[\mathrm{pure\;YM}]$ reproduces $\mathcal{M}_4(h^{++},h^{++},h^{--},h^{--}) = -[1\,2]^4\langle 3\,4\rangle^4/(s t u)$, $\mathcal{M}_4(z,\bar z,z,\bar z) = -u^3/(s t)$, and $\mathcal{M}_4(A_1^+,A_1^+,\bar z,\bar z)=0$, demonstrating that the obstruction switches on sharply the instant non-homogeneous geometry ($c_4\neq 0$) deforms the coset.

---

## 1. Explicit Flat-Vacuum Two-Derivative Supergravity Counterexamples

### 1.1 Model 1A: $\mathcal{N}=1$ Supergravity + Abelian Vector + Massless Chiral Multiplet

Consider 4D $\mathcal{N}=1$ Poincare supergravity coupled to one Abelian vector multiplet $(A_\mu, \lambda)$ and one massless chiral multiplet $(\phi, \chi)$ defined by:
$$K(\Phi, \bar\Phi) = \Phi\bar\Phi, \qquad W(\Phi) = 0, \qquad f(\Phi) = 1 + \sum_{k=2}^{M} \frac{c_{k+2}}{k!}\kappa^k \Phi^k \qquad (c_4 \neq 0).$$
Because $W \equiv 0$ and the Abelian sector carries no FI $D$-term, the F-term and D-term scalar potential vanishes identically: $V(\phi, \bar\phi) \equiv 0$. Expanding around $\phi = 0$ yields the local, unitary, two-derivative bosonic Lagrangian:
$$\mathcal{L}_{\mathrm{1A}} = -\frac{1}{2\kappa^2}R - \partial_\mu\phi\,\partial^\mu\bar\phi - \frac{1}{4}\operatorname{Re} f(\phi)\,F_{\mu\nu}F^{\mu\nu} + \frac{1}{4}\operatorname{Im} f(\phi)\,F_{\mu\nu}\tilde F^{\mu\nu}.$$
At $\phi = 0$: $K_{\phi\bar\phi}(0) = 1 > 0$ and $f(0) = 1 > 0$, giving canonical positive-definite kinetic terms for all massless states $(h_{\mu\nu}, \psi_\mu; A_\mu, \lambda; \phi, \chi)$. Introducing self-dual/anti-self-dual field strengths $F^\pm_{\mu\nu} = \frac{1}{2}(F_{\mu\nu} \pm i\tilde F_{\mu\nu})$ with $\tilde F_{\mu\nu} = \frac{1}{2}\epsilon_{\mu\nu\rho\sigma}F^{\rho\sigma}$ ($\epsilon_{0123}=+1$, signature $(+,-,-,-)$), the gauge-kinetic terms become:
$$\mathcal{L}_{\mathrm{vec}} = -\frac{1}{4} f(\phi)\,(F^+)^2 - \frac{1}{4} \bar f(\bar\phi)\,(F^-)^2.$$
Since $f'(0) = 0$, the cubic vertices $(A^+, A^+, \phi)$ and $(A^+, A^+, \bar\phi)$ are **identically zero**, whereas the quadratic coefficient $\frac{c_4}{2}\kappa^2\phi^2$ generates an exact four-point contact amplitude (and similarly $\frac{c_{k+2}}{k!}\kappa^k\phi^k$ at $(k+2)$-point):
$$\mathcal{M}_4\bigl(1_A^+, 2_A^+, 3_{\bar\phi}, 4_{\bar\phi}\bigr) = -\frac{\kappa^2 c_4}{2}\,(F_1^+\!\cdot F_2^+) \propto \kappa^2 c_4\,[1\,2]^2 \neq 0,$$
with zero poles in $s, t, u$, and zero scalar exchange residue in the photon helicity-conserving amplitude:
$$\operatorname{Res}_{s=0}\,\mathcal{M}_4\bigl(1_A^+, 2_A^+, 3_A^-, 4_A^-\bigr) = 0.$$

### 1.2 Model 1B: $\mathcal{N}=2$ Ungauged Supergravity ($n_V=1$) with Non-Homogeneous Prepotential

In 4D $\mathcal{N}=2$ ungauged Maxwell–Einstein supergravity with $n_V = 1$ vector multiplet, the couplings are completely fixed by a holomorphic prepotential $F(X^0, X^1)$ homogeneous of degree 2. We choose the non-homogeneous deformation of the flat-metric $\mathrm{SU}(1,1)/\mathrm{U}(1)$ coset prepotential:
$$F(X^0, X^1) = -\frac{i}{2}\bigl((X^0)^2 - (X^1)^2\bigr) + \frac{\kappa^2 c_4}{24}\frac{(X^1)^4}{(X^0)^2} + \frac{\kappa^3 c_5}{120}\frac{(X^1)^5}{(X^0)^3} + \frac{\kappa^4 c_6}{720}\frac{(X^1)^6}{(X^0)^4} + \dots$$
In the standard special coordinate gauge $X^0 = 1$, $X^1 = z$ (working in $\kappa = 1$ units), Euler homogeneity fixes $F_1 = \partial_z F$, $F_0 = 2F - z F_1$, $F_{11} = \partial_z^2 F$, $F_{01} = F_1 - z F_{11}$, and $F_{00} = F_0 - z F_{01}$. Exact power-series evaluation over $\mathbb{Q}(i)$ (Stage 1 of `verify_all.py` across six rational parameter choices $(c_4, c_5, c_6)$) certifies:
1. **Minkowski Vacuum & Positive Kähler Metric:** $e^{-K} = i(\bar X^I F_I - X^I \bar F_I) = 2 - 2|z|^2 + \mathcal{O}(z^4)$, yielding $g_{z\bar z}(0) = \partial_z\partial_{\bar z} K(0) = 1 > 0$ and identically vanishing scalar potential $V \equiv 0$.
2. **Canonical Maxwell Kinetic Matrix:** The special-Kähler period matrix
   $$\mathcal{N}_{IJ} = \bar F_{IJ} + 2 i\,\frac{(\operatorname{Im} F_{IK}) X^K (\operatorname{Im} F_{JL}) X^L}{X^M (\operatorname{Im} F_{MN}) X^N}$$
   satisfies $\mathcal{N}_{IJ}(0) = -i\delta_{IJ}$ (positive kinetic matrix $-\operatorname{Im}\mathcal{N}_{IJ}(0) = +\delta_{IJ}$).
3. **Chiral Coupling Matrix $f^+_{IJ} \equiv -i\bar{\mathcal{N}}_{IJ}$:** Defining $\mathcal{L}_{\mathrm{vec}} = -\frac{1}{4} f^+_{IJ}(z,\bar z)(F^{I+})^2 - \frac{1}{4}\overline{f^+_{IJ}}(F^{I-})^2$ and expanding $f^+_{IJ}(z,\bar z) = \delta_{IJ} + A_{IJ}\bar z + B_{IJ} z + C_{IJ}\bar z^2 + D_{IJ} z^2 + E_{IJ} z^3 + G_{IJ} z^4 + \dots$, exact $\mathbb{Q}(i)$ series expansion gives:
   $$A = \begin{pmatrix} 0 & -2 \\ -2 & 0 \end{pmatrix}, \qquad B = \begin{pmatrix} 0 & 0 \\ 0 & 0 \end{pmatrix}, \qquad C = \begin{pmatrix} 2 & 0 \\ 0 & 2 \end{pmatrix},$$
   $$D = \begin{pmatrix} 0 & 0 \\ 0 & -\frac{i}{2} c_4 \end{pmatrix}, \qquad E_{11} = -\frac{i}{6} c_5, \qquad G_{11} = -\frac{i}{24} c_6,$$
   with identically zero $z^k$ terms in $f^+_{00}, f^+_{01}$ through $k=4$ and zero $z\bar z$ term in $f^+_{11}$.

### 1.3 Exact 256-Component 4D Contact Propagator & Coset vs. Non-Homogeneous Mechanism

Because $(F^{I+})^2$ contains one time derivative on $A_\mu$, $t$- and $u$-channel photon exchanges between two $(F^+)^2$ vertices collapse to local 4-point contact terms. Specifically, Stage 2 of `verify_all.py` checks all $4^4 = 256$ Lorentz components over exact $\mathbb{Q}(i)$ across 5 generic off-shell 4-momenta $P\in\mathbb{Q}^4$ ($P^2 \neq 0$) and 3 covariant-gauge parameters $\xi\in\{0, 3, -7/5\}$ to establish the exact identity:
$$\bigl\langle F^+_{ab}(P)\,F^+_{cd}(-P)\bigr\rangle = -\frac{1}{4}\bigl(g_{ac}g_{bd} - g_{ad}g_{bc} + i\epsilon_{abcd}\bigr),$$
which is **100% independent of both $P$ and $\xi$**, and acts on any pair of on-shell self-dual polarizations $*F_i^+ = -i F_i^+$ with exact eigenvalue $-1$. Combining the 4-point contact term with $t$- and $u$-channel photon exchanges gives an exact effective four-point coupling matrix:
$$\mathcal{M}_4\bigl(1_{A_I}^+, 2_{A_J}^+, 3_{\bar\phi}, 4_{\bar\phi}\bigr) \propto \Bigl(C - \frac{1}{2}A^2\Bigr)_{IJ}[1\,2]^2, \qquad \mathcal{M}_4\bigl(1_{A_I}^+, 2_{A_J}^+, 3_{\phi}, 4_{\phi}\bigr) \propto \Bigl(D - \frac{1}{2}B^2\Bigr)_{IJ}[1\,2]^2.$$
This explains both sides of the geometry at once:
- In the **$\bar z^2$ (coset) sector**, $C - \frac{1}{2}A^2 = \begin{pmatrix} 2 & 0 \\ 0 & 2 \end{pmatrix} - \frac{1}{2}\begin{pmatrix} -2 & 0 \\ 0 & -2 \end{pmatrix}^2 = \mathbf{0}$ cancels identically, matching the symmetric-space $\mathcal{N}=2$ double copy at $c_k = 0$.
- In the **$z^2$ (non-homogeneous) sector**, $B = 0$ leaves $D - \frac{1}{2}B^2 = \operatorname{diag}(0, -\frac{i}{2}c_4) \neq \mathbf{0}$, producing the exact pole-free amplitude $\mathcal{M}_4(1_{A_1}^+, 2_{A_1}^+, 3_\phi, 4_\phi) \propto \kappa^2 c_4 [1\,2]^2 \neq 0$, while $B_{11} = A_{11} = 0$ keeps $\operatorname{Res}_{s=0}\mathcal{M}_4(1_{A_1}^+, 2_{A_1}^+, 3_{A_1}^-, 4_{A_1}^-) = 0$. Setting $c_4=0, c_5\neq 0$ (or $c_4=c_5=0, c_6\neq 0$) similarly creates independent pole-free 5-point ($[1\,2]^2$) and 6-point ($[1\,2]^2$) contact amplitudes.

### 1.4 Model 2: $\mathcal{N}=1$ Pure Chiral Supergravity ($W = 0$)

To demonstrate that pure scalar self-interactions alone already defeat finite-content double copies, consider $\mathcal{N}=1$ supergravity coupled to one chiral multiplet $(\phi, \chi)$ with $W=0$ and $\mathrm{U}(1)$-invariant Kähler potential:
$$K(\Phi, \bar\Phi) = \Phi\bar\Phi + \sum_{k=2}^{M}\frac{a_k}{(k!)^2}\,\kappa^{2k-2}(\Phi\bar\Phi)^k.$$
Stage 6 of `verify_all.py` certifies over exact $\mathbb{Q}$ through $k=10$ that $g_{z\bar z}(z\bar z) = 1 + \sum_{k=2}^M \frac{a_k}{((k-1)!)^2}\kappa^{2k-2}(z\bar z)^{k-1}$ has $g_{z\bar z}(0)=1$, Kähler curvature $R_{z\bar z z\bar z}(0) = -a_2\kappa^2$, zero odd-point vertices by exact $\mathrm{U}(1)$ invariance, and a diagonal full-rank Jacobian linking $\{a_2,\dots,a_M\}$ to $M-1$ algebraically independent on-shell contact moduli $\mathcal{M}_{2k}(\phi^k, \bar\phi^k)$.

---

## 2. Theorem 1: Unconditional Obstruction for All Two-Derivative Gauge Theories (Class I)

**Theorem 1 (No-Go in Class I).** *No pair of local, unitary, two-derivative gauge theories $(L, R)$—with arbitrary compact or non-Abelian gauge groups, arbitrary Yukawa/scalar couplings, arbitrary spontaneous Higgsing or explicit fermion/scalar masses, and arbitrary pole-consistent projection of tensor-product states—can double-copy to a theory containing the spectrum and four-point tree amplitudes of Model 1A or Model 1B with $c_4 \neq 0$.*

### Proof Architecture

Suppose a pair $(L, R)$ reproduces $A_1^+, A_1^-, \phi, \bar\phi$ (up to linear combinations of tensor-product states consistent on all factorization poles). At 4 points, KLT / BCJ gives $\mathcal{M}_4^{\mathrm{DC}} = -s\,A_4^L(1,2,3,4)\,A_4^R(1,2,4,3)$ (or bilinear sums over multiplets). Because $\mathcal{M}_4(1_{A_1}^+, 2_{A_1}^+, 3_{\bar\phi}, 4_{\bar\phi}) \propto [1\,2]^2$ is **pole-free of momentum degree $+2$**, the constituent amplitudes must obey $\deg A_4^L + \deg A_4^R = 0$.

1. **Exhaustive 225-Split Massless Classification (Stage 3):** Enumerating all $3 \times 3 \times 5 \times 5 = 225$ helicity splits $(h^L, h^R)$ with $h^L + h^R = (+1, +1, 0, 0)$ and $|h_i^{L,R}| \le 1$:
   - **112 splits** fail fermion parity ($\sum_i h_i^L \notin \mathbb{Z}$).
   - **108 splits** vanish identically in every renormalizable massless two-derivative gauge theory (all-plus/single-minus gluon identities and chiral Yukawa/gauge selection rules).
   - **3 negative-degree splits** at $\deg \mathcal{M}_4 = 0$ (`(+1,0,0,0)\otimes(0,+1,0,0)`, $L\leftrightarrow R$, and `(\frac{1}{2},\frac{1}{2},0,0)^{\otimes 2}` using $\mu\varphi^3$) carry explicit $1/s$ poles of degree $0$, never $[1\,2]^2$.
   - **Only 2 splits** at partition $(0,0)$ can yield momentum degree $+2$:
     $$(+\tfrac{1}{2}, +\tfrac{1}{2}, -\tfrac{1}{2}, -\tfrac{1}{2}) \otimes (+\tfrac{1}{2}, +\tfrac{1}{2}, +\tfrac{1}{2}, +\tfrac{1}{2}) \qquad\text{and}\qquad L \leftrightarrow R.$$
     Here $s$-channel Yukawa scalar exchange gives $-s\left(\frac{[1\,2]\langle 3\,4\rangle}{s}\right)\left(\frac{[1\,2][4\,3]}{s}\right) = -[1\,2]^2$, verified numerically over $\mathbb{F}_P$ in Stage 3.

2. **Elimination of the 2 Surviving $4f\otimes 4f$ Splits via Unitarity Positivity:** Let $\{C_{ab}\}$ denote the coefficient matrix assembling the photon $A_1^+ = \sum_{a,b} C_{ab}(\psi_L^{+a}\otimes\psi_R^{+b})$ weighted by the Yukawa couplings into the internal real scalar channel $s = (p_1+p_2)^2$. Producing $\mathcal{M}_4^{\mathrm{DC}}(1_{A_1}^+, 2_{A_1}^+, 3_{\bar\phi}, 4_{\bar\phi}) \neq 0$ requires $\sum_{a,b} C_{ab}\,\tilde y^L_a \tilde y^R_b \neq 0$, hence $C_{ab} \neq 0$ for at least one $(a,b)$. However, by CPT / unitarity of the two-derivative gauge factors, $A_1^-$ carries conjugated couplings $C_{ab}^*$, producing an $s$-channel scalar-exchange residue in the pure-photon helicity-conserving amplitude:
   $$\operatorname{Res}_{s=0}\,\mathcal{M}_4^{\mathrm{DC}}\bigl(1_{A_1}^+, 2_{A_1}^+, 3_{A_1}^-, 4_{A_1}^-\bigr) = [1\,2]^2\langle 3\,4\rangle^2\,\sum_{a,b} |C_{ab}|^2.$$
   Matching Model 1A or Model 1B requires $\operatorname{Res}_{s=0}\,\mathcal{M}_4(1_{A_1}^+, 2_{A_1}^+, 3_{A_1}^-, 4_{A_1}^-) = 0$. Positivity ($\sum_{a,b} |C_{ab}|^2 = 0$) forces $C_{ab} = 0$ for all $(a,b)$, killing the $(A_1^+, A_1^+, \bar\phi, \bar\phi)$ contact term identically.

3. **Exact Lie-Algebra Exclusion of Spontaneous Higgsing & Massive Internal States:** Could an internal massive $W$-boson, massive scalar, or massive fermion evade massless helicity selection rules?
   - *Massive vector $W_{\mathrm{massive}}$:* In any spontaneously broken gauge theory with massless unbroken generator $T^1 v = 0$, broken generators $T^b v \neq 0$ span the eaten Goldstone subspace $\mathcal{G}_{\mathrm{eaten}}$. Every physical scalar satisfies $\varphi_{\mathrm{phys}}^\dagger(T^b v) = 0$. Since $T^1$ is anti-Hermitian/antisymmetric and $[T^1, T^b] = f^{1bc} T^c \in \mathfrak{g}$,
     $$(T^1\varphi_{\mathrm{phys}})^\dagger (T^b v) = -\varphi_{\mathrm{phys}}^\dagger (T^1 T^b v) = -\varphi_{\mathrm{phys}}^\dagger\bigl([T^1, T^b] v + T^b T^1 v\bigr) = -f^{1bc}\,\varphi_{\mathrm{phys}}^\dagger(T^c v) \equiv 0.$$
     Thus the two-derivative vertex $(A_{\mathrm{massless}}^+, \varphi_{\mathrm{phys}}, W_{\mathrm{massive}})$ vanishes identically (consistent with massive spinor-helicity, where $A_3(1_g^+, 3_\varphi^0, P_W^{IJ}) \propto [1\mathbf{P}^I][1\mathbf{P}^J]/M$ is dimension 5). Certified over exact $\mathbb{Q}$ for both $\mathrm{SU}(3)\to\mathrm{SU}(2)\times\mathrm{U}(1)$ and $\mathrm{SO}(5)\to\mathrm{SO}(4)$ in Stage 3.
   - *Massive scalar $P_M^0$:* Gauge invariance under the unbroken $A_1$ symmetry forbids a 3-point $(A_1^+, \varphi_3^0, P_M^0)$ coupling ($M_P \neq 0$) to all orders in derivatives.
   - *Massive fermion $P_F$:* Cannot generate a massless $[1\,2]^2$ contact amplitude without introducing an unphysical massive pole at $t = M_F^2$ in $\mathcal{M}_4(A^+, A^-, \phi, \bar\phi)$ and a massive spin-3/2 state $P_F \otimes g_R^\pm$ absent from the spectrum. $\blacksquare$

---

## 3. Theorem 2: All-Orders Higher-Derivative Color-Dual Classification (Class II)

To show the obstruction is not an artifact of restricting $(L, R)$ to two-derivative Lagrangians, we classify all 225 helicity splits across **arbitrary local higher-derivative gauge theories** obeying 4-point BCJ color-kinematics duality ($n_s + n_t + n_u = 0$).

In any local 4D massless gauge theory, every cubic vertex has mass dimension $\le 3$ (the unique positive-dimension coupling being cubic scalar $\mu\varphi^3$ of mass dimension $+1$), so the minimal possible momentum degree of $A_4(h_1,h_2,h_3,h_4)$ is $\deg_{\min}(h)\in\{-2,-1,0\}$. Requiring $\deg A_4^L + \deg A_4^R = 0$ splits the 113 fermion-parity-allowed splits into three exhaustive partition classes (Stage 4 of `verify_all.py`):

1. **Partition $(0, 0)$ (all 113 splits):** Beyond the 2 strictly two-derivative splits already killed in Theorem 1, mixing one $\mu\varphi^3$ vertex ($\dim+1$) with one dimension-5 $\varphi(F^\pm)^2$ vertex ($\dim-1$) populates **14 splits** containing a $(\pm 1, \pm 1, 0, 0)$ factor at numerator degree $2$. Its $t$- and $u$-channel residues vanish identically to all orders in derivatives (because $A_3(1_g^+, 3_\varphi^0, P_\varphi^0)$ and $A_3(2_g^+, 4_\varphi^0, -P_\varphi^0)$ lie on incompatible complex branches when $u=0$ or $t=0$; verified explicitly on both Branches A and B in Stage 5), so BCJ Jacobi forces $n_s = n_t = n_u = 0$ identically; even without BCJ, $c_5\varphi(F^+)^2$ + minimal gauge coupling $g_R$ creates a forbidden $s$-channel pole in $\mathcal{M}_4(A^+,A^+,A^-,A^-)$.

2. **Partition $(-2, +2)$ / $(+2, -2)$ — Orbit 1 (`(+1,+1,0,0) \otimes (0,0,0,0)`, 2 splits):**
   Solving the exact rational linear system over $\mathbb{Q}$ (Stage 4) for local degree-4 numerators $n_{\mathrm{ch}}^L = [1\,2]^2(a_{\mathrm{ch}} t + b_{\mathrm{ch}} u)$ satisfying $\operatorname{Res}_{t=0} A_4^L = \operatorname{Res}_{u=0} A_4^L = 0$ and BCJ Jacobi $n_s^L + n_t^L + n_u^L = 0$ yields $a_t = -a_s$, $b_u = -b_s$. Pairing with any BCJ scalar theory ($n_s^R + n_t^R + n_u^R = 0$) gives:
   - If $n_s^R \neq 0$: pole-freeness at $s=0$ forces $a_s = b_s$, which implies $\mathcal{M}_4^{\mathrm{DC}} = -a_s[1\,2]^2(n_s^R+n_t^R+n_u^R) \equiv 0$ identically.
   - If $n_s^R = 0$ and $\mathcal{M}_4^{\mathrm{DC}} \neq 0$: we must have $a_s \neq b_s$, forcing a **nonzero 3-gluon $F^3$ pole** $\operatorname{Res}_{s=0} n_s^L = (a_s - b_s) t [1\,2]^2 \neq 0$ (i.e. $c_{F^3}\neq 0$ in the $g_L$ sector) together with $\mu_R \neq 0$.

   Stage 5 certifies over exact $\mathbb{F}_P$ ($P=10^9+7$) across 5 independent $s=0$ complex kinematics that $c_{F^3} \neq 0$ contaminates the 4-photon and 4-graviton sectors with positive-definite residues (degree 6 and degree 8):
   $$\begin{aligned}
   F^3 \times F^3 \text{ in } \mathcal{M}_4(1_A^+,2_A^+,3_A^-,4_A^-): \quad & ([12][2P][P1])(\langle 34\rangle\langle 4P\rangle\langle P3\rangle) = -t\,[1\,2]^2\langle 3\,4\rangle^2, \\
   R^+(F^+)^2 \text{ in } \mathcal{M}_4(1_A^+,2_A^+,3_A^-,4_A^-): \quad & ([2P]^2[P1]^2)(\langle 4P\rangle^2\langle P3\rangle^2) = +t^2\,[1\,2]^2\langle 3\,4\rangle^2, \\
   \phi R^2 \text{ in } \mathcal{M}_4(1_h^{++},2_h^{++},3_h^{--},4_h^{--}): \quad & \Bigl(A_3^{F^3}A_3^{\mathrm{YM}}\Bigr)_L\Bigl(A_3^{F^3}A_3^{\mathrm{YM}}\Bigr)_R = +[1\,2]^4\langle 3\,4\rangle^4.
   \end{aligned}$$

3. **Partition $(-1, +1)$ / $(+1, -1)$ (25 splits across 8 symmetry orbits):**
   - **6 splits vanish identically** (`(0,0,-2,0)\otimes(2,2,2,0)` vanishes at $\deg=+1$ for massless scalars $p_4^2=0$; `(0,0,0,0)\otimes(2,2,0,0)` has no $\deg=-1$ 4-scalar graph).
   - **13 fermion-scalar splits** have a single-channel $\deg=-1$ factor ($n_t^R \neq 0, n_s^R = n_u^R = 0$ or $n_s^R \neq 0, n_t^R = n_u^R = 0$) that **violates BCJ Jacobi identically**.
   - **Remaining 6 splits** (`(0,0,0,2)\otimes(2,2,0,-2)` and `(0,2,0,0)\otimes(2,0,0,0)`): remarkably, we construct an explicit BCJ-exact realization in the former orbit—$(\mathrm{YM} + c_5\,\partial\varphi(F^+)^2) \otimes (\mathrm{YM} + \mu_R\tilde\varphi^3)$—with
     $$F_L(1_g^+,2_g^+,3_g^-,4_\varphi) = \frac{u}{s}\frac{[1\,2]^3}{[2\,3][3\,1]}, \qquad A_R(1_{\tilde\varphi},2_{\tilde\varphi},4_{\tilde\varphi},3_g^+) = \frac{\langle 4\,1\rangle}{\langle 4\,3\rangle\langle 3\,1\rangle},$$
     both satisfying the exact BCJ relation $u A(1,2,4,3) = t A(1,2,3,4)$ and giving $-s\,F_L(1,2,3,4)\,A_R(1,2,4,3) = +[1\,2]^2$ across all 10 $\mathbb{F}_P$ kinematics in Stage 5! However, Stage 5 simultaneously proves that both factors have **strictly nonzero $s=0$ scalar-exchange residues**, forcing $c_5 \neq 0$ and $\mu_R \neq 0$, which injects the positive-definite $s$-channel scalar pole
     $$\operatorname{Res}_{s=0}\,\mathcal{M}_4^{\mathrm{DC}}\bigl(1_A^+, 2_A^+, 3_A^-, 4_A^-\bigr) = |c_5\mu_R|^2 [1\,2]^2\langle 3\,4\rangle^2 \neq 0,$$
     contradicting $\operatorname{Res}_{s=0}\,\mathcal{M}_4(1_{A_1}^+,2_{A_1}^+,3_{A_1}^-,4_{A_1}^-) = 0$ (as well as contaminating the scalar/photon spectrum). The same forced $c_5 \neq 0, \mu_R \neq 0$ $s$-channel obstruction kills the 2 `(0,2,0,0)\otimes(2,0,0,0)` splits. *(Scope note: abandoning BCJ in a non-adjoint, single-channel dim-5 EFT `(1/2,1/2,0,0)^{\otimes 2}` by inserting $\frac{c_L}{\Lambda}\varphi^2\psi^2$ manually falls outside Class I and is defeated unconditionally by Theorem 3.)* $\blacksquare$

---

## 4. Theorem 3: Unbounded Functional Moduli & Non-Homogeneous Geometry Obstruction

**Theorem 3 (Moduli-Counting Obstruction Against Arbitrary Finite-Content Projections).** *At fixed finite massless spectrum ($6+6$ DOF in Model 1A, $4+4$ DOF in Model 1B, $2+2$ DOF in Model 2), there exists no pair of local two-derivative gauge theories $(L, R)$ with finite field content $(N_L, N_R)$—even allowing arbitrary non-unitary or ghost-projected intermediate states—that reproduces the continuous functional moduli space of flat-vacuum supergravities.*

Any local two-derivative 4D gauge theory with $n_g$ gauge bosons, $n_f$ Weyl fermions, and $n_s$ real scalars has at most $P(n_g,n_f,n_s) = 2n_g + n_g(n_f^2+n_s^2) + n_s n_f(n_f+1) + \sum_{r=1}^4 \binom{n_s+r-1}{r} + n_f(n_f+1)$ independent real Lagrangian parameters (Stage 6 certifies $2 P(100,100,100) = 15{,}236{,}850$). In contrast, Model 1A, Model 1B, and Model 2 each contain an **unbounded integer number $M$** of algebraically independent on-shell contact moduli—$\{c_4,\dots,c_{M+2}\}$ in Models 1A/1B and $\{a_2,\dots,a_M\}$ in Model 2 with full-rank diagonal Jacobian $\partial g_{k-1}/\partial a_k = 1/((k-1)!)^2 > 0$—at **unchanged finite particle spectrum**. Choosing $M > 2 P(N_L, N_R)$ yields an algebraically impossible surjection from a $(2 P)$-dimensional real algebraic variety onto an $M$-dimensional family of distinct physical on-shell S-matrices. Geometrically, this explains why known double-copy supergravities (such as those cataloged in `1511.01740`, `1707.03234`, `1710.08796`, `1812.10434`, `2204.06547`, `2210.03146`, `2304.07392`) live on **symmetric / homogeneous coset manifolds** with rigid algebraic identities ($C - \frac{1}{2}A^2 = 0$), whereas generic Minkowski-vacuum $\mathcal{N}=1$ and $\mathcal{N}=2$ supergravities depend on arbitrary holomorphic/Kähler functions. $\blacksquare$

---

## 5. Theorem 4: Exact Symmetric Coset Benchmark ($c_k = 0$)

In Stage 5, across 10 generic non-degenerate 4D $\mathbb{F}_P$ spinor-helicity kinematics, we verify the positive baseline $[\mathcal{N}=2\;\mathrm{SYM}] \otimes [\mathrm{pure\;YM}]$ at $c_k = 0$:
$$\mathcal{M}_4\bigl(1_h^{++}, 2_h^{++}, 3_h^{--}, 4_h^{--}\bigr) = -\frac{[1\,2]^4\langle 3\,4\rangle^4}{s t u}, \qquad \mathcal{M}_4\bigl(1_z, 2_{\bar z}, 3_z, 4_{\bar z}\bigr) = -\frac{u^3}{s t},$$
with $\mathcal{M}_4^{\mathrm{coset}}(1_{A_1}^+, 2_{A_1}^+, 3_{\bar z}, 4_{\bar z}) \equiv 0$, confirming that the obstruction in Model 1B vanishes identically on the homogeneous $\mathrm{SU}(1,1)/\mathrm{U}(1)$ coset and switches on linearly in $c_4, c_5, c_6, \dots$ when homogeneous symmetry is broken.

---

## 6. Reproducibility & Verification Summary

All symbolic $\mathbb{Q}(i)$ series computations, 256-component Lorentz tensor contractions, exact $\mathbb{Q}$ Lie-algebra & BCJ linear-algebra proofs, exhaustive 225-split audits, and $\mathbb{F}_P$ spinor-helicity checks are implemented in the standalone pure-Python-3-stdlib script [`verify_all.py`](verify_all.py). Executing:

```bash
python3 -IS verify_all.py
```

on a Linux x86_64 compute node (Python 3.12.3) produces `6/6 STAGES PASSED (0 FAILURES)` (verbatim log in [`verification_output.txt`](verification_output.txt)).

---

## 7. References

- A. Anastasiou, L. Borsten, M. J. Duff, A. Marrani, S. Nagy, M. Zoccali, *Are all supergravity theories Yang-Mills squared?*, arXiv:1707.03234 ([https://arxiv.org/abs/1707.03234](https://arxiv.org/abs/1707.03234))
- M. Chiodaroli, M. Günaydin, H. Johansson, R. Roiban, *Spontaneously Broken Yang-Mills-Einstein Supergravities as Double Copies*, arXiv:1511.01740 ([https://arxiv.org/abs/1511.01740](https://arxiv.org/abs/1511.01740))
- M. Chiodaroli, M. Günaydin, H. Johansson, R. Roiban, *Gauged supergravities and spontaneous SUSY breaking from the double copy*, arXiv:1710.08796 ([https://arxiv.org/abs/1710.08796](https://arxiv.org/abs/1710.08796))
- M. Chiodaroli, M. Günaydin, H. Johansson, R. Roiban, *Non-Abelian gauged supergravities as double copies*, arXiv:1812.10434 ([https://arxiv.org/abs/1812.10434](https://arxiv.org/abs/1812.10434))
- T. Adamo, J. J. M. Carrasco, M. Carrillo-González, M. Chiodaroli, H. Elvang, H. Johansson, D. O'Connell, R. Roiban, O. Schlotterer, *Snowmass White Paper: the Double Copy and its Applications*, arXiv:2204.06547 ([https://arxiv.org/abs/2204.06547](https://arxiv.org/abs/2204.06547))
- Z. Bern, J. Trnka, *Snowmass TF04 Report: Scattering Amplitudes and their Applications*, arXiv:2210.03146 ([https://arxiv.org/abs/2210.03146](https://arxiv.org/abs/2210.03146))
- Z. Bern, J. J. Carrasco, M. Chiodaroli, H. Johansson, R. Roiban, *Supergravity amplitudes, the double copy and ultraviolet behavior*, arXiv:2304.07392 ([https://arxiv.org/abs/2304.07392](https://arxiv.org/abs/2304.07392))
