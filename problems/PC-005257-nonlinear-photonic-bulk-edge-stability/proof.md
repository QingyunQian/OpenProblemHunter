# Partial Bulk–Edge Correspondence and Boundary Stability Characterization for Nonlinearity-Induced Photonic Phases (PC-005257)

**Claim (`partial result`):** Partial resolution of PC-005257 for conservative, finite-range, $U(1)$-symmetric Hamiltonian photonic lattices $\mathfrak{L}_{\mathrm{phot}}$ in $d \in \{1, 2\}$. Specifically: (i) rigorous symplectic/Krein bulk–edge correspondence (Theorems 2 and 2') is established in the Krein-definite regime $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ and $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$ for positive-frequency gaps $I_{\mathrm{gap}} \subset (0,\infty)$; (ii) in the Krein-indefinite regime (Theorem 4 Regime B), bulk data alone are provably insufficient and Theorem 4 classifies the additional non-bulk boundary and spectral data that must be computed case by case rather than deriving boundary stability from bulk data alone; (iii) the Hamilton–Krein instability index identity (Theorem 3) and nonlinear orbital Lyapunov stability modulo $U(1)$ (Corollary 6.1) are proved for **finite lattices and finite-width periodic strips** (not the infinite half-space hosting an extended background with $0 \in \sigma_{\mathrm{ess}}(\mathcal{H})$); and (iv) non-conservative / non-Hamiltonian lattices are excluded.

## 1. Executive Summary, Scope, and Relation to Prior Work

We investigate when bulk data of a stationary nonlinear state in a conservative photonic lattice with an intensity-dependent refractive index (or intensity-dependent coupling) predict robust, **dynamically stable** edge excitations, including genuinely **nonlinearity-induced topological phases** whose linear limit is topologically trivial and stationary states whose spatial intensity **varies in space in the bulk** or **relaxes in a boundary layer** when a boundary is cut.

Our main conclusions provide a partial resolution of PC-005257 in four steps:

1. **Class of lattices and stationary states (§2)**: Conservative $U(1)$-symmetric Hamiltonian photonic coupled-mode lattices on $\Lambda \subseteq \mathbb{Z}^d$ ($d=1,2$) with $M \ge 2$ internal modes per unit cell and local real-valued energy functional $\mathcal{E}[\psi,\bar\psi]$ (covering self-phase modulation, cross-phase modulation, saturable Kerr indices, and Kerr-modulated couplers), together with bounded bulk stationary states $\psi_{*,B} \in \ell^\infty(\mathbb{Z}^d;\mathbb{C}^M)$ (which need not be spatially uniform) and bulk-asymptotic half-space stationary states $\psi_{*,E}$ satisfying $|\psi_{*,E}(x) - \psi_{*,B}(x)| \to 0$ as $x_1 \to \infty$.
2. **Why naive uniform-intensity nonlinear Bloch invariants fail (§3)**: Even for spatially uniform bulk states, a nonlinear Bloch invariant computed from the frozen self-consistent Hamiltonian $H_{\mathrm{NL}}(\psi_*)$ fails to predict edge excitations and their stability for three independent structural reasons:
   - *Linearization mismatch*: Small excitations $\delta\psi$ around $\psi_* e^{-i\mu t}$ obey the symplectic Bogoliubov–de Gennes (BdG) equation $i\partial_t \Phi = \mathcal{L}_{\mathrm{BdG}}(\psi_*)\Phi = J\mathcal{H}_{\mathrm{BdG}}(\psi_*)\Phi$, where the diagonal block $A(\psi_*)$ differs from $H_{\mathrm{NL}}(\psi_*) - \mu I$ by an $O(1)$ nonlinear Jacobian factor (e.g., $2g|\psi_*|^2$ vs. $g|\psi_*|^2$) and the off-diagonal pairing block $B(\psi_*)$ is $O(1)$ in any nonlinearity-induced phase. We prove analytically and verify numerically a **triple separation** $C(H_{\mathrm{NL}}) \neq C(A) \neq C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}})$ in a purely on-site Kerr Qi–Wu–Zhang (QWZ) lattice.
   - *Boundary relaxation non-uniqueness and bifurcation failure*: Introducing a boundary changes $\psi_{*,E}$ in a boundary layer. Even in a **defect-free** open chain with positive-semidefinite bulk Hessian, multiple bulk-asymptotic boundary-relaxed branches coexist—one dynamically stable ($n_- = 0$) and one Krein-unstable ($n_- = 2, \mathrm{Im}\,\omega > 0$)—while tuning a boundary Kerr parameter drives the bulk-asymptotic branch into a **saddle-node fold bifurcation** where it disappears altogether.
   - *Krein / modulational instability*: Even when bulk BdG topology forces an in-gap edge mode, if $\mathcal{H}_{\mathrm{BdG},E}$ is indefinite, opposite-Krein-signature collisions produce $\mathrm{Im}\,\omega > 0$ and destroy dynamical stability.
3. **Rigorous Real-Space Symplectic Bulk–Edge Correspondence (§4–§5)**:
   - **Theorem 1 (Boundary Continuation & Exponential Relaxation)**: Via a weighted-space ($\ell^2_\eta$) Newton–Kantorovich / Implicit Function argument combined with Combes–Thomas resolvent decay, a unique exponentially bulk-asymptotic half-space state $|\psi_{*,E}(x) - \psi_{*,B}(x)| \le C e^{-\kappa x_1}$ exists whenever the boundary-cut homotopy Hessian stays boundedly invertible on the non-gauge subspace, with breakdown characterized by a boundary saddle-node fold.
   - **Theorem 2 (2D Real-Space Krein Bulk–Edge Theorem with $U(1)$ Goldstone Mode)**: Every nonzero stationary state of an autonomous $U(1)$-symmetric lattice carries a Goldstone zero mode $\Phi_0 = (i\psi_*, -i\bar\psi_*)^T \in \ker \mathcal{H}_{\mathrm{BdG}}$, violating the strict positivity hypothesis $\mathcal{H}_{\mathrm{BdG}} > 0$ of existing linear bosonic BdG bulk–edge proofs (Peano & Schulz-Baldes 2018). Using Jacobson's spectral identity for $G = \mathcal{H}_{\mathrm{BdG}}^{1/2} J \mathcal{H}_{\mathrm{BdG}}^{1/2}$, C$^*$-algebraic Toeplitz quotient continuity for $\sqrt{\cdot}$, and $\varepsilon$-regularization $\mathcal{H}_\varepsilon = \mathcal{H} + \varepsilon I$, we prove that whenever $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ and $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$, the spectrum is purely real ($\sigma(\mathcal{L}_{\mathrm{BdG},E}) \subset \mathbb{R}$) and for every positive-frequency bulk gap $I_{\mathrm{gap}} = (\omega_-,\omega_+) \subset (0,\infty)$, the real-space bulk Krein–Chern number $C_{\mathrm{Krein}}(I_{\mathrm{gap}}) \in \mathbb{Z}$ (equivalently the real-space Krein–Bott index on non-uniform/disordered states) **exactly equals** the quantized edge spectral flow / edge current across $I_{\mathrm{gap}}$, strictly invariant under arbitrary spatially varying bulk intensity and arbitrary $1$-confined boundary intensity relaxation.
   - **Theorem 2' (1D Inversion-Protected Krein–Zak / Krein–Resta Correspondence)**: Under inversion symmetry $\mathcal{P}$ preserving the boundary termination and $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$, the Krein–Zak phase $\gamma_{\mathrm{Krein-Zak}} \in \{0,\pi\}$ (equivalently the parity product $\xi(0)\xi(\pi) \in \{\pm 1\}$ and real-space Krein–Resta polarization $P_{\mathrm{Krein}} \in \{0, \frac{1}{2}\}$) predicts dynamically stable ($\mathrm{Im}\,\omega = 0$) in-gap edge excitations in $I_{\mathrm{gap}} \subset (0,\infty)$. We also establish why unshifted chiral symmetry $\Gamma \mathcal{L}\Gamma = -\mathcal{L}$ around $\omega=0$ is structurally incompatible with $\mathcal{H}_{\mathrm{BdG}} \succeq 0$ and generically exposes zero modes to tangent-bifurcation Krein instability.
4. **Finite-Sample / Periodic-Strip Stability Criterion & Minimal Additional Boundary Data (§6)**:
   - **Theorem 3 (Hamilton–Krein Instability Index & Fixed-$k_\parallel$ Krein–Pontryagin Identity on Finite Lattices and Periodic Strips)**: For finite lattices (where total optical power $N[\psi] < \infty$ and $\ker\mathcal{H}_{\mathrm{BdG},E} = \mathrm{span}\{\Phi_0\}$) and finite-width periodic strips at fixed parallel momentum $k_\parallel$, we give a self-contained proof of $k_r + 2 k_c + 2 k_i^- = n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-$ (with Vakhitov–Kolokolov index $n_0^- = \mathbf{1}_{\{dN/d\mu < 0\}}$) and $n_+(\mathcal{L}(k_\parallel)) + n_i^-(\mathcal{L}(k_\parallel)) = n_-(\mathcal{H}(k_\parallel))$. Consequently (**Corollary 6.1**), on a finite lattice or periodic strip with a non-gauge spectral gap around $0$, $n_-(\mathcal{H}_{\mathrm{BdG},E}) = n_0^-$ (in particular $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$ with $dN/d\mu > 0$) yields **complete spectral stability** ($k_r = k_c = k_i^- = 0$) and **nonlinear orbital Lyapunov stability** modulo $U(1)$. On an infinite half-space with an extended bulk background ($\liminf_{|x|\to\infty}|\psi_{*,B}(x)| > 0$), $N[\psi] = \infty$, $dN/d\mu$ is undefined, $\Phi_0 \notin \ell^2$, and $0$ can lie in $\sigma_{\mathrm{ess}}(\mathcal{H})$, so Theorem 3 and Corollary 6.1 are **not** claimed in that infinite-volume setting (though Krein-definite half-space **spectral** stability $\sigma(\mathcal{L}_{\mathrm{BdG},E}) \subset \mathbb{R}$ holds independently by Theorem 2 Part 1).
   - **Theorem 4 (Partial Classification & Additional Data Listed in the Indefinite Regime)**: When $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ and $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$ (Regime A), Theorem 2 guarantees dynamically stable topological edge excitations. When $\mathcal{H}_{\mathrm{BdG},E}$ or $\mathcal{H}_{\mathrm{BdG},B}$ is indefinite (Regime B), bulk data alone are provably insufficient; rather than deriving stability from bulk data alone, Theorem 4 specifies the additional non-bulk data that must be computed: (i) existence and branch selection of the bulk-asymptotic boundary-relaxed state $\psi_{*,E}$, (ii) bulk spectral stability ($\sigma(\mathcal{L}_{\mathrm{BdG},B}) \subset \mathbb{R}$) together with uniform Krein signature across the gap-bounding bands, and (iii) on finite lattices / periodic strips, the excess negative Morse index $n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-$ together with verification that no negative-Krein boundary modes collide with the positive-Krein bulk/edge spectrum.

### 1.1. Explicit Delineation Beyond Prior Work

To separate known results from the new contributions proved here:
- **Known prior results imported or adapted:**
  1. *Linear bosonic BdG bulk–edge correspondence:* Schulz-Baldes, Kellendonk, & Richter (2000, `arXiv:cond-mat/9912186`) and Peano & Schulz-Baldes (2018, `arXiv:1708.08798`, Theorem 6) establish the Toeplitz C$^*$-algebraic bulk–edge correspondence for disordered bosonic BdG operators under strict positivity $\mathcal{H}_{\mathrm{BdG}} \ge c I > 0$ (assuming $0 \notin \sigma(\mathcal{H}_{\mathrm{BdG}})$ and no $U(1)$ Goldstone kernel), and Peano & Schulz-Baldes (§5, Prop. 8) identify qualitative Krein instabilities in indefinite chiral systems.
  2. *Finite-dimensional / solitary-wave Hamilton–Krein & orbital stability theory:* Kapitula, Kevrekidis, & Sandstede (2004), Kapitula & Stefanov (2012, `arXiv:1210.6005`), and Grillakis, Shatah, & Strauss (1987) establish the Hamilton–Krein instability index identity and orbital stability modulo $U(1)$ for finite-dimensional or localized-solitary-wave Hamiltonian systems.
- **New contributions beyond Peano–Schulz-Baldes (2018) and classical Hamilton–Krein:**
  1. *Failure mechanisms specific to autonomous nonlinear photonic lattices (§3, Prop. 3.1):* Analytical proof and numerical verification of a **triple separation** $C(H_{\mathrm{NL}}) \neq C(A) \neq C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}})$ in a strictly Hamiltonian purely on-site repulsive Kerr–QWZ lattice with trivial linear limit, together with a defect-free ($V_{\mathrm{edge}}=0$) coexisting-branch counterexample and boundary saddle-node fold (§7.1).
  2. *Boundary-relaxation bridge into the Toeplitz edge ideal (§4, Lemma 4.1 & Theorem 1):* Weighted-space ($\ell^2_\eta$) Combes–Thomas / Newton–Kantorovich continuation showing how boundary intensity relaxation $\psi_{*,E} - \Pi\psi_{*,B}$ sits inside the Toeplitz edge ideal $\mathcal{E}$ via the strictly gapped amplitude (Higgs) Hessian $L_+ = A + B$, even while the phase-Goldstone operator $L_- = A - B$ is gapless.
  3. *Overcoming the universal $U(1)$ Goldstone zero-mode obstruction (§5, Lemmas 5.1–5.3 & Theorems 2, 2'):* Removing the strict positivity barrier $\mathcal{H}_{\mathrm{BdG}} > 0$ of Peano & Schulz-Baldes (2018) when $0 \in \sigma(\mathcal{H}_{\mathrm{BdG}})$ (for $\mathcal{H}_{\mathrm{BdG},B}, \mathcal{H}_{\mathrm{BdG},E} \succeq 0$) by combining Jacobson spectral equivalence, Toeplitz quotient continuity of $\sqrt{\cdot}$ under boundary relaxation, $\varepsilon$-regularization with $O(\sqrt{\varepsilon})$ norm convergence, and positive-frequency gap Chern summation strictly above $\omega = 0$; plus the 1D inversion-protected Krein–Zak / real-space Krein–Resta correspondence on modulated nonlinear states.
  4. *Minimal non-bulk data isolation & 1D/2D PDE counterexamples (§6.2, §7):* Combining the finite-lattice/periodic-strip Hamilton–Krein count with boundary continuation to isolate the minimal non-bulk inputs in Regime B (Theorem 4) and verifying all regimes numerically on coupled nonlinear PDEs (Tests 1–8).

All theorems, analytical phase boundaries, real-space invariants on non-uniform/disordered states, failure counterexamples, and full nonlinear RK4 time evolutions are independently verified to machine precision in [`verify_all.py`](verify_all.py) (output recorded verbatim in [`verification_output.txt`](verification_output.txt)).

---

## 2. Class of Photonic Lattices, Stationary States, and Symplectic BdG Linearization

### 2.1. Hamiltonian Coupled-Mode Photonic Lattices

Let $\Lambda \subseteq \mathbb{Z}^d$ ($d \in \{1, 2\}$) be either the full bulk lattice $\Lambda_B = \mathbb{Z}^d$, the half-space $\Lambda_E = \mathbb{N}_0 \times \mathbb{Z}^{d-1}$, a periodic-open ribbon/cylinder $\Lambda_R = \{0,\dots,L_1-1\} \times \mathbb{Z}^{d-1}$, or a finite open sample. Each unit cell $x \in \Lambda$ carries $M \ge 2$ optical modes (resonators, waveguides, or polarization/sublattice components), with complex field envelope $\psi = \{\psi_{x,\alpha}\}_{x\in\Lambda,\alpha=1,\dots,M}$.

We consider the class $\mathfrak{L}_{\mathrm{phot}}$ of **local, conservative, $U(1)$-gauge-invariant Hamiltonian photonic lattices** governed by the coupled-mode equation
$$
i\partial_t \psi_{x,\alpha} = \frac{\partial \mathcal{E}[\psi,\bar\psi]}{\partial \bar\psi_{x,\alpha}} =: F_{x,\alpha}(\psi),
\tag{2.1}
$$
where the real-valued optical energy functional $\mathcal{E}[\psi,\bar\psi]$ has finite range $R < \infty$:
$$
\mathcal{E}[\psi,\bar\psi] = \sum_{|x-y|\le R} \psi_x^\dagger (H_0)_{xy} \psi_y + \sum_{x \in \Lambda} \mathcal{U}_x\!\left(\{\psi_{x+r},\bar\psi_{x+r}\}_{|r|\le R}\right).
\tag{2.2}
$$
Here:
- $H_0 = H_0^\dagger$ is a bounded, finite-range Hermitian tight-binding operator (representing linear resonator detunings, evanescent waveguide couplings, and synthetic magnetic Peierls phases as in coupled-resonator optical waveguides and photonic Chern lattices; cf. Mehrabad–Mittal–Hafezi 2023, Sone et al. 2024).
- Each local nonlinear density $\mathcal{U}_x \in C^3$ is real-valued and $U(1)$-invariant: $\mathcal{U}_x(\{e^{i\theta}\psi_{x+r}\}) = \mathcal{U}_x(\{\psi_{x+r}\})$ for all $\theta \in \mathbb{R}$, with uniformly bounded derivatives on bounded sets $\|\psi\|_\infty \le C_0$.

This class encompasses all standard conservative photonic intensity-dependent refractive-index nonlinearities:
1. **On-site Kerr (self-phase and cross-phase modulation)**: $\mathcal{U}_x = \sum_\alpha \frac{g_\alpha}{2}|\psi_{x,\alpha}|^4 + \sum_{\alpha<\beta} g_{\alpha\beta} |\psi_{x,\alpha}|^2 |\psi_{x,\beta}|^2$.
2. **Saturable refractive index**: $\mathcal{U}_x = \sum_\alpha \frac{g_\alpha}{\sigma}\big(|\psi_{x,\alpha}|^2 - \frac{1}{\sigma}\ln(1 + \sigma |\psi_{x,\alpha}|^2)\big)$ with $\sigma > 0$.
3. **Kerr-modulated inter-waveguide/link-resonator couplers**: $\mathcal{U}_x = \frac{\gamma}{2} |\mathbf{c}^\dagger \psi_{\mathcal{N}(x)}|^4$ (arising from a Kerr-nonlinear coupler supermode $\phi_x = \mathbf{c}^\dagger \psi_{\mathcal{N}(x)}$).

Note that $U(1)$ gauge invariance implies $F(e^{i\theta}\psi) = e^{i\theta}F(\psi)$ and conservation of both total optical power (norm) $N[\psi] = \sum_{x,\alpha} |\psi_{x,\alpha}|^2$ and energy $\mathcal{E}[\psi,\bar\psi]$. (Non-Hamiltonian nonlinear equations whose cross-terms break $\partial^2 \mathcal{E}/\partial I_\alpha \partial I_\beta = \partial^2 \mathcal{E}/\partial I_\beta \partial I_\alpha$, such as the analytically solvable cross-term model in Eq. (S5) of Sone et al. 2024, do not possess a symmetric energy Hessian $\mathcal{H}_{\mathrm{BdG}}$ and are excluded from $\mathfrak{L}_{\mathrm{phot}}$ unless symmetrized to a genuine energy functional.)

### 2.2. Stationary Nonlinear States and Boundary Relaxation

A **stationary nonlinear state** (optical relative equilibrium) with real frequency (chemical potential) $\mu \in \mathbb{R}$ has the monochromatic form $\psi(t) = e^{-i\mu t}\psi_*$, where $\psi_* \in \ell^\infty(\Lambda; \mathbb{C}^M)$ solves the stationary Euler–Lagrange equation
$$
F(\psi_*) = \mu \psi_* \quad \Longleftrightarrow \quad \nabla_{\bar\psi}\mathcal{G}_\mu[\psi_*] = 0, \qquad \mathcal{G}_\mu[\psi,\bar\psi] := \mathcal{E}[\psi,\bar\psi] - \mu N[\psi].
\tag{2.3}
$$
Crucially, we do **not** assume that the bulk stationary state $\psi_{*,B}$ on $\mathbb{Z}^d$ is spatially uniform: we cover any bounded periodic, superlattice-modulated, quasiperiodic, or covariant disordered stationary state $\psi_{*,B} = (\psi_{*,B;\omega})_{\omega\in\Omega}$ generating a covariant family of local operators in the crossed-product C$^*$-algebra $\mathcal{A} = C(\Omega)\rtimes \mathbb{Z}^d$ (Schulz-Baldes, Kellendonk, & Richter 2000; Peano & Schulz-Baldes 2018).

When a physical boundary is introduced on the half-space $\Lambda_E = \mathbb{N}_0 \times \mathbb{Z}^{d-1}$, let $\Pi : \ell^2(\mathbb{Z}^d;\mathbb{C}^M) \to \ell^2(\Lambda_E;\mathbb{C}^M)$ denote coordinate restriction (extended pointwise to $\ell^\infty$). Because finite-range couplings crossing $x_1 = 0$ are severed, $\Pi \psi_{*,B}$ is in general **not** a stationary state of the half-space equation $F_E(\psi) = \mu\psi$. We say a half-space stationary state $\psi_{*,E}$ is **bulk-asymptotic** (or **$1$-confined to $\psi_{*,B}$**) if
$$
\lim_{x_1 \to \infty} \sup_{x_\parallel \in \mathbb{Z}^{d-1}} \big|\psi_{*,E}(x_1, x_\parallel) - \psi_{*,B}(x_1, x_\parallel)\big| = 0,
\tag{2.4}
$$
and **exponentially bulk-asymptotic** if $|\psi_{*,E}(x_1, x_\parallel) - \psi_{*,B}(x_1, x_\parallel)| \le C e^{-\kappa x_1}$ for some $C, \kappa > 0$.

### 2.3. Symplectic Bogoliubov–de Gennes (BdG) Linearization and Real Krein Structure

Write a perturbed optical field as $\psi(t) = e^{-i\mu t}(\psi_* + \delta\psi(t))$. Expanding (2.1) to first order in $(\delta\psi, \overline{\delta\psi})$ yields the linear Bogoliubov–de Gennes system on the particle-hole (Nambu) Hilbert space $\mathcal{H}_{\mathrm{ph}} := \mathcal{H} \oplus \mathcal{H}$ with $\mathcal{H} = \ell^2(\Lambda;\mathbb{C}^M)$:
$$
i\partial_t \Phi(t) = \mathcal{L}_{\mathrm{BdG}}(\psi_*)\Phi(t), \qquad \Phi(t) := \begin{pmatrix} \delta\psi(t) \\ \overline{\delta\psi(t)} \end{pmatrix},
\tag{2.5}
$$
where
$$
\mathcal{L}_{\mathrm{BdG}}(\psi_*) = J \mathcal{H}_{\mathrm{BdG}}(\psi_*), \qquad J = \begin{pmatrix} I & 0 \\ 0 & -I \end{pmatrix}, \qquad \mathcal{H}_{\mathrm{BdG}}(\psi_*) = \begin{pmatrix} A(\psi_*) & B(\psi_*) \\ B(\psi_*)^\dagger & \overline{A(\psi_*)} \end{pmatrix}.
\tag{2.6}
$$
Here the blocks $A, B \in \mathcal{B}(\mathcal{H})$ are the exact second Wirtinger derivatives of $\mathcal{G}_\mu$:
$$
A_{ij}(\psi_*) = \frac{\partial^2 \mathcal{G}_\mu}{\partial \bar\psi_i \partial \psi_j}\bigg|_{\psi_*}, \qquad B_{ij}(\psi_*) = \frac{\partial^2 \mathcal{G}_\mu}{\partial \bar\psi_i \partial \bar\psi_j}\bigg|_{\psi_*}.
\tag{2.7}
$$
Because $\mathcal{G}_\mu$ is real-valued and smooth, $A = A^\dagger$ is Hermitian and $B = B^T$ is complex symmetric (so $B^\dagger = \bar B$). Therefore:
1. **Self-adjoint Hessian**: $\mathcal{H}_{\mathrm{BdG}}(\psi_*) = \mathcal{H}_{\mathrm{BdG}}(\psi_*)^\dagger$ is a bounded self-adjoint operator on $\mathcal{H}_{\mathrm{ph}}$, representing the exact second variation of the grand-canonical energy:
   $$
   \mathcal{G}_\mu[\psi_* + \delta\psi] = \mathcal{G}_\mu[\psi_*] + \frac{1}{2}\langle \Phi, \mathcal{H}_{\mathrm{BdG}}(\psi_*)\Phi\rangle + O(\|\delta\psi\|^3).
   \tag{2.8}
   $$
2. **Real Krein space symmetries**: Equipping $\mathcal{H}_{\mathrm{ph}}$ with the indefinite Krein inner product $[\Phi, \Psi]_J := \langle \Phi, J\Psi\rangle$ and particle-hole involution $K = \begin{pmatrix} 0 & I \\ I & 0 \end{pmatrix}$ ($K^2 = I, KJ = -JK$), the generator $\mathcal{L} = \mathcal{L}_{\mathrm{BdG}}(\psi_*)$ is **$J$-self-adjoint** and **particle-hole symmetric (PHS)**:
   $$
   \mathcal{L}^\dagger = J \mathcal{L} J, \qquad K \overline{\mathcal{L}} K = -\mathcal{L}.
   \tag{2.9}
   $$
   Consequently, $\sigma(\mathcal{L})$ has fourfold symmetry $\sigma(\mathcal{L}) = \overline{\sigma(\mathcal{L})} = -\sigma(\mathcal{L}) = -\overline{\sigma(\mathcal{L})}$. An excitation mode $\mathcal{L}\Phi = \omega\Phi$ is **spectrally stable** iff $\mathrm{Im}\,\omega = 0$ (and semisimple); for any real eigenvalue $\omega \in \mathbb{R}$, its **Krein signature** is $\kappa(\Phi) := \mathrm{sgn}\,\langle \Phi, J\Phi\rangle \in \{+1, -1, 0\}$, related to the Hessian energy by
   $$
   \langle \Phi, \mathcal{H}_{\mathrm{BdG}} \Phi\rangle = \langle \Phi, J\mathcal{L}\Phi\rangle = \omega \langle \Phi, J\Phi\rangle.
   \tag{2.10}
   $$
3. **Exact Bloch form for spatially periodic states**: If $\psi_{*,B}$ is translation-invariant (or periodic up to a gauge wavevector $\mathbf{k}_0$ with $2\mathbf{k}_0 \equiv 0 \pmod{2\pi}$), expanding $\delta\psi(x) = e^{i\mathbf{k}\cdot x} u_{\mathbf{k}} + e^{-i\mathbf{k}\cdot x}\bar v_{\mathbf{k}}$ gives the exact momentum-space BdG Hessian
   $$
   \mathcal{H}_{\mathrm{BdG}}(\mathbf{k}) = \begin{pmatrix} A(\mathbf{k}) & B(\mathbf{k}) \\ B(\mathbf{k})^\dagger & \overline{A(-\mathbf{k})} \end{pmatrix},
   \tag{2.11}
   $$
   where the hole block is $\overline{A(-\mathbf{k})}$ (not $\overline{A(\mathbf{k})}$ when time-reversal is broken).
4. **Universal $U(1)$ Goldstone zero mode**: Differentiating $F(e^{i\theta}\psi_*) = \mu e^{i\theta}\psi_*$ at $\theta = 0$ yields the exact identity
   $$
   \mathcal{H}_{\mathrm{BdG}}(\psi_*)\Phi_0 = 0, \qquad \Phi_0 := \begin{pmatrix} i\psi_* \\ -i\bar\psi_* \end{pmatrix}.
   \tag{2.12}
   $$
   Moreover, along a smooth family $\mu \mapsto \psi_*(\mu)$ of stationary states, differentiating $F(\psi_*(\mu)) = \mu\psi_*(\mu)$ with respect to $\mu$ yields
   $$
   \mathcal{H}_{\mathrm{BdG}}(\psi_*)\Psi_1 = -i J \Phi_0, \qquad \Psi_1 := \begin{pmatrix} \partial_\mu \psi_* \\ \overline{\partial_\mu \psi_*} \end{pmatrix}, \qquad \langle \Psi_1, \mathcal{H}_{\mathrm{BdG}}(\psi_*)\Psi_1\rangle = \frac{dN}{d\mu}.
   \tag{2.13}
   $$
   Hence $\mathcal{L}_{\mathrm{BdG}}\Phi_0 = 0$ and $\mathcal{L}_{\mathrm{BdG}}\Psi_1 = -i\Phi_0$: for **every** nonzero stationary state $\psi_* \neq 0$ of an autonomous $U(1)$-symmetric photonic lattice, $0 \in \sigma(\mathcal{H}_{\mathrm{BdG}}(\psi_*))$ always holds.

---

## 3. Why Naive Uniform-Intensity Nonlinear Bloch Invariants Fail

Writing the stationary equation (2.3) in the state-dependent form $F(\psi) = H_{\mathrm{NL}}(\psi)\psi$, prior works (e.g., Sone et al. 2024; Tuloup et al. 2020) define nonlinear Bloch invariants from the fixed-intensity eigenvalue problem $H_{\mathrm{NL}}(\mathbf{k},\psi(\mathbf{k}))\psi(\mathbf{k}) = E(\mathbf{k})\psi(\mathbf{k})$ at uniform unit-cell intensity $w = \sum_\alpha |\psi_\alpha(\mathbf{k})|^2$. Below we establish three rigorous failure mechanisms proving that such invariants are neither sufficient nor necessary to predict robust, dynamically stable edge excitations.

### 3.1. Mechanism 1: Linearization Mismatch ($H_{\mathrm{NL}}(\psi_*)$ vs. $A(\psi_*)$ vs. $\mathcal{L}_{\mathrm{BdG}}(\psi_*)$)

For pure on-site Kerr nonlinearity $\mathcal{U}_x = \sum_\alpha \frac{g_\alpha}{2}|\psi_{x,\alpha}|^4$, the frozen nonlinear Hamiltonian is $H_{\mathrm{NL}}(\psi_*) = H_0 + \mathrm{diag}(g_\alpha |\psi_{*,x,\alpha}|^2)$, whereas the exact dynamical BdG blocks (2.7) are
$$
A(\psi_*) = H_0 - \mu I + \mathrm{diag}\!\left(2 g_\alpha |\psi_{*,x,\alpha}|^2\right), \qquad B(\psi_*) = \mathrm{diag}\!\left(g_\alpha \psi_{*,x,\alpha}^2\right).
\tag{3.1}
$$
Thus $A(\psi_*)$ carries a **factor-of-2** nonlinear index shift relative to $H_{\mathrm{NL}}(\psi_*) - \mu I$, and the anomalous pairing block $B(\psi_*)$ has magnitude $|B| \sim |g|\,|\psi_*|^2 = O(1)$ whenever nonlinearity is strong enough to induce a topological phase transition from a trivial linear limit.

**Proposition 3.1 (Exact Triple Separation of Phase Boundaries).** *Consider the 2D Hamiltonian purely on-site Kerr–QWZ lattice (Model 2) with $h_0(\mathbf{k}) = \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (m_0 + \cos k_x + \cos k_y)\sigma_z$, $m_0 > 2$ (trivial linear limit, $C_{\mathrm{lin}} = 0$), and repulsive on-site Kerr $g_1, g_2 > 0$. The uniform sublattice-2 state $\psi_{*,B}(x) = (0, \sqrt{I_0})^T$ is an exact stationary state for all $I_0 \ge 0$ with $\mu = -(m_0 + 2) + g_2 I_0$ and positive-semidefinite bulk Hessian $\mathcal{H}_{\mathrm{BdG},B}(\mathbf{k}) \succeq 0$. Let $x := g_2 I_0 > 0$. The upper-band topological phase transitions at $\mathbf{k} = (\pi,\pi)$ and $\mathbf{k} \in \{(0,\pi),(\pi,0)\}$ occur at three distinct sets of critical intensities:*
1. *Frozen nonlinear Hamiltonian $H_{\mathrm{NL}}(\psi_{*,B})$*: $x^{(1)}_{\mathrm{NL}} = 2(m_0 - 2)$, $x^{(2)}_{\mathrm{NL}} = 2 m_0$.
2. *Diagonal BdG block $A(\psi_{*,B})$ alone*: $x^{(1)}_A = m_0 - 2$, $x^{(2)}_A = m_0$.
3. *True symplectic BdG operator $\mathcal{L}_{\mathrm{BdG}}(\psi_{*,B})$*:
   - *At $(\pi,\pi)$*: $\omega_1(\pi,\pi) = 2m_0 - x$ equals $\omega_2(\pi,\pi) = \sqrt{(4+x)^2 - x^2} = \sqrt{16 + 8x}$, giving
     $$
     x^{(1)}_{\mathrm{BdG}} = 2(m_0 + 2) - 4\sqrt{m_0 + 2}.
     \tag{3.2}
     $$
   - *At $(0,\pi)$ and $(\pi,0)$*: $\omega_1(0,\pi) = 2m_0 + 2 - x$ equals $\omega_2(0,\pi) = \sqrt{(2+x)^2 - x^2} = 2\sqrt{1 + x}$, giving
     $$
     x^{(2)}_{\mathrm{BdG}} = 2(m_0 + 2) - 2\sqrt{2(m_0 + 2)}.
     \tag{3.3}
     $$

*Proof.* Direct substitution of $\psi_{*,B} = (0, \sqrt{I_0})^T$ into $(H_0 + \mathrm{diag}(g_1|\psi_1|^2, g_2|\psi_2|^2))\psi_{*,B} = \mu\psi_{*,B}$ uses $h_0(0,0) = (m_0+2)\sigma_z$, giving $\mu = -(m_0+2) + g_2 I_0$. In $H_{\mathrm{NL}}(\mathbf{k}) = h_0(\mathbf{k}) + \mathrm{diag}(0, x)$, the $\sigma_z$ mass is $m_0 - x/2$, which crosses $2$ at $x = 2(m_0-2)$ and $0$ at $x = 2m_0$. In $A(\mathbf{k}) = h_0(\mathbf{k}) - \mu I + \mathrm{diag}(0, 2x) = (m_0+2)I + \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (m_0 - x + \cos k_x + \cos k_y)\sigma_z$, the $\sigma_z$ mass is $m_0 - x$, crossing $2$ at $x = m_0 - 2$ and $0$ at $x = m_0$. Finally, at the time-reversal-invariant momenta $\mathbf{k}^* \in \{(\pi,\pi), (0,\pi), (\pi,0)\}$, $\sin k_x = \sin k_y = 0$, so $A(\mathbf{k}^*)$ and $B = \mathrm{diag}(0, x)$ are simultaneously diagonal; the two positive Bogoliubov eigenvalues are $\omega_1(\mathbf{k}^*) = A_{11}(\mathbf{k}^*)$ and $\omega_2(\mathbf{k}^*) = \sqrt{A_{22}(\mathbf{k}^*)^2 - x^2}$. At $(\pi,\pi)$, $A_{11} = 2m_0 - x$ and $A_{22} = 4 + x$, so $(2m_0-x)^2 = 16 + 8x \iff x^2 - 4(m_0+2)x + 4(m_0^2-4) = 0$, whose physical root ($x < 2m_0$) is (3.2). At $(0,\pi)$ and $(\pi,0)$, $A_{11} = 2m_0 + 2 - x$ and $A_{22} = 2 + x$, so $(2m_0+2-x)^2 = 4(1+x) \iff x^2 - 4(m_0+2)x + 4m_0(m_0+2) = 0$, whose physical root ($x < 2m_0+2$) is (3.3). Evaluating at $m_0 = 2.5$ ($g_2 = 1$):
- $x^{(1)}_A = 0.5 < x^{(1)}_{\mathrm{BdG}} = 9 - 6\sqrt{2} \approx 0.514719 < x^{(1)}_{\mathrm{NL}} = 1.0$,
- $x^{(2)}_A = 2.5 < x^{(2)}_{\mathrm{BdG}} = 3.0 < x^{(2)}_{\mathrm{NL}} = 5.0$.
Hence:
- For $I_0 \in (0.515, 1.0)$ (e.g., $I_0 = 0.80$), $C(H_{\mathrm{NL}}) = 0$ (predicts trivial!) while $C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}}) = -1$ (true chiral edge modes exist!).
- For $I_0 \in (2.5, 3.0)$ (e.g., $I_0 = 2.75$), $C(A) = +1$ while $C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}}) = -1$ (the off-diagonal pairing block $B$ alone flips the Chern number!).
- For $I_0 \in (3.0, 5.0)$ (e.g., $I_0 = 3.50$), $C(H_{\mathrm{NL}}) = -1$ while $C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}}) = +1$ (opposite chirality!). $\square$

An analogous linearization mismatch occurs in 1D (Model 1, §7.1): at $I_0 = 0.50$ and $I_0 = 0.70$, the frozen Hamiltonian $H_{\mathrm{NL}}(\psi_*)$ has $|t_{1,\mathrm{NL}}| > t_2$ ($\gamma_{\mathrm{NL}} = 0$, trivial), while $\mathcal{L}_{\mathrm{BdG}}(\psi_*)$ has $\gamma_{\mathrm{Krein-Zak}} = \pi$ and supports dynamically stable in-gap edge excitations.

### 3.2. Mechanism 2: Boundary Intensity Relaxation, Non-Uniqueness, and Saddle-Node Failure

Cutting an open boundary removes couplings across $x_1 = 0$, forcing $\psi_{*,E}$ to relax in a boundary layer. This causes two failure modes invisible to any bulk calculation:
1. **Non-uniqueness of boundary-relaxed branches**: Even with *zero* boundary defects and a strictly convex repulsive bulk energy ($\mathcal{H}_{\mathrm{BdG},B} \succeq 0$), the nonlinear boundary equation $F_E(\psi_{*,E}) = \mu\psi_{*,E}$ can admit **multiple** distinct stationary solutions $\psi_{*,E}^{(1)}, \psi_{*,E}^{(2)}$ converging exponentially to the *exact same* bulk state $\psi_{*,B}$ (explicitly verified in Test 3 at $V_{\mathrm{edge}} = 0$: Branch 1 has $n_- = 0$ and is dynamically stable, while Branch 2 has $n_- = 2$ and suffers a quadruple Krein instability $\omega = 0.7444 \pm 0.0427 i$).
2. **Saddle-node disappearance of the bulk-asymptotic branch**: Varying a boundary-layer refractive index or Kerr coefficient can drive the minimal-energy branch $\psi_{*,E}$ into a fold bifurcation where the smallest non-gauge eigenvalue of the real-part Hessian $L_+ = A + B$ crosses zero and the bulk-asymptotic stationary state ceases to exist (explicitly verified in Test 3 at $g_{\mathrm{edge}}^* = -1.582446$), even though $\psi_{*,B}$ and its bulk invariants are completely unchanged.

### 3.3. Mechanism 3: Krein / Modulational Instability of Topologically Predicted Edge Modes

Because $\mathcal{L}_{\mathrm{BdG}} = J\mathcal{H}_{\mathrm{BdG}}$ is $J$-self-adjoint rather than Hermitian, eigenvalues can leave the real axis via **tangent bifurcations** at $\omega = 0$ (creating purely imaginary pairs $\pm i\gamma$) or **quadruple Krein collisions** at $\omega_r \in \mathbb{R}\setminus\{0\}$ (creating quartets $\{\pm\omega_r \pm i\gamma\}$) whenever modes of **opposite Krein signature** intersect and couple via $B(\psi_*)$ (Peano & Schulz-Baldes 2018; Kapitula–Kevrekidis–Sandstede 2004). Even if the bulk is completely stable ($\mathcal{H}_{\mathrm{BdG},B} \succeq 0$) and has $C_{\mathrm{Krein}} = -1$, a boundary-layer negative Hessian direction ($n_-(\mathcal{H}_{\mathrm{BdG},E}) > 0$) introduces negative-Krein boundary modes that collide with positive-Krein modes and generate exponentially growing edge instabilities ($\mathrm{Im}\,\omega > 0$, verified in Tests 3 and 8).

---

## 4. Existence and Exponential Decay of Boundary-Relaxed Stationary States (Theorem 1)

We now establish rigorous sufficient conditions guaranteeing that a bulk stationary state $\psi_{*,B}$ relaxes to an exponentially bulk-asymptotic half-space stationary state $\psi_{*,E}$ when a boundary is introduced.

Fix a bulk stationary state $\psi_{*,B} \in \ell^\infty(\mathbb{Z}^d;\mathbb{C}^M)$ solving $F_B(\psi_{*,B}) = \mu\psi_{*,B}$. To treat half-space relaxation in a translation-invariant or periodic parallel direction $x_\parallel \in \mathbb{Z}^{d-1}$ (or finite parallel strip/1D chain $\Lambda_E = \mathbb{N}_0$), work in the Banach space of $x_1$-decaying perturbations around $\Pi\psi_{*,B}$:
$$
\mathcal{X}_\eta := \Big\{\phi \in \ell^2(\Lambda_E;\mathbb{C}^M) : \|\phi\|_{\eta} := \big\|e^{\eta x_1}\phi\big\|_{\ell^2(\Lambda_E)} < \infty\Big\} \quad (\eta \ge 0),
$$
with the corresponding Nambu space $\mathcal{X}_{\eta,\mathrm{ph}} = \{(\phi, \bar\phi)^T : \phi \in \mathcal{X}_\eta\}$. For a periodic parallel background (fixing parallel unit cell of size $q_\parallel$, or $d=1$), $\mathcal{X}_\eta$ reduces to weighted $\ell^2_\eta(\mathbb{N}_0; \mathbb{C}^{q_\parallel M})$.

Consider a smooth one-parameter family of boundary-cut nonlinear maps $F_E^{(s)}(\psi) := (1-s) F_{\mathrm{dec}}(\psi) + s F_E(\psi)$ for $s \in [0, 1]$, where $F_{\mathrm{dec}}(\psi) := F_E(\psi) + \big(\Pi F_B(\psi_{*,B}) - F_E(\Pi\psi_{*,B})\big)$ adds the finite-range boundary compensation source $r_0 := \Pi F_B(\psi_{*,B}) - F_E(\Pi\psi_{*,B})$ supported strictly within the boundary strip $0 \le x_1 < R$. At $s = 0$, $\psi^{(0)} := \Pi\psi_{*,B}$ is an exact solution: $F_E^{(0)}(\Pi\psi_{*,B}) = \mu\Pi\psi_{*,B}$. At $s = 1$, $F_E^{(1)} = F_E$ is the physical open-boundary equation. Write $\psi^{(s)} = \Pi\psi_{*,B} + \phi^{(s)}$ and define the real-differentiable map $G(s, \phi) := F_E^{(s)}(\Pi\psi_{*,B} + \phi) - \mu(\Pi\psi_{*,B} + \phi)$.

**Lemma 4.1 (Combes–Thomas Exponential Decay of Local Hessians).** *Let $\mathcal{H}$ be a bounded self-adjoint finite-range operator of range $R$ on $\ell^2(\mathbb{N}_0;\mathbb{C}^K)$ with a spectral gap $0 \notin \sigma(\mathcal{H})$ and gap distance $g := \mathrm{dist}(0, \sigma(\mathcal{H})) = \|\mathcal{H}^{-1}\|^{-1} > 0$. Then for every $\eta \in [0, \eta_{\max}]$ with $\eta_{\max} := R^{-1}\ln\!\big(1 + g / (2 \|\mathcal{H}\|_R)\big)$ (where $\|\mathcal{H}\|_R := \sup_x \sum_{|y-x|\le R} \|\mathcal{H}_{xy}\|$), the conjugated operator $\mathcal{H}_\eta := e^{\eta X_1}\mathcal{H}e^{-\eta X_1}$ is boundedly invertible on $\ell^2$ with $\|\mathcal{H}_\eta^{-1}\| \le 2 g^{-1}$, and hence $\mathcal{H}^{-1}$ maps $\mathcal{X}_\eta$ boundedly to $\mathcal{X}_\eta$.*

*Proof.* For each matrix element with $|x_1 - y_1| \le R$ and $\eta \ge 0$, $|e^{\eta(x_1 - y_1)} - 1| \le e^{\eta R} - 1$ (since $1 - e^{-\eta R} \le e^{\eta R} - 1$). Because $\mathcal{H} = \mathcal{H}^\dagger$ has equal row and column $\ell^1$-norm supremum $\|\mathcal{H}\|_R$, Schur's test gives $\|\mathcal{H}_\eta - \mathcal{H}\| \le (e^{\eta R} - 1)\|\mathcal{H}\|_R$. For $\eta \le \eta_{\max} = R^{-1}\ln\!\big(1 + g/(2\|\mathcal{H}\|_R)\big)$, $(e^{\eta R} - 1)\|\mathcal{H}\|_R \le g/2$, so Neumann series inversion of $\mathcal{H}_\eta = \mathcal{H}(I + \mathcal{H}^{-1}(\mathcal{H}_\eta - \mathcal{H}))$ yields $\|\mathcal{H}_\eta^{-1}\| \le \|\mathcal{H}^{-1}\| / (1 - \frac{1}{2}) = 2g^{-1}$. $\square$

**Theorem 1 (Existence and Exponential Localization of Boundary-Relaxed Stationary States).** *Let $\psi_{*,B}$ be a bounded bulk stationary state of a lattice in $\mathfrak{L}_{\mathrm{phot}}$ at frequency $\mu$, and assume the boundary-cut homotopy $s \in [0, 1]$ admits a continuous branch $\phi^{(s)} \in \mathcal{X}_0$ solving $G(s, \phi^{(s)}) = 0$ (or, for direct single-step existence without continuation, assume $\mathcal{H}_0 := \mathcal{H}_{\mathrm{BdG},E}(\Pi\psi_{*,B})$ is invertible on $\mathcal{X}_{0,\mathrm{ph}}$ with $\|\mathcal{H}_0^{-1}\| = \beta$ and local Lipschitz constant $L_D$ of $D\mathcal{H}_{\mathrm{BdG},E}$ on the ball $B_{2\beta\|r_0\|}(\Pi\psi_{*,B})$ satisfying the Newton–Kantorovich condition $2 \beta^2 L_D \|r_0\| < 1$). Suppose that at every $s \in [0, 1]$ (resp. at $s = 0$), the real Fréchet derivative $D_\phi G(s, \phi^{(s)})$—identified on $\mathcal{X}_{0,\mathrm{ph}}$ with the half-space BdG Hessian $\mathcal{H}_{\mathrm{BdG},E}(\psi^{(s)})$—satisfies the spectral gap condition*
$$
\inf_{s \in [0,1]} \mathrm{dist}\!\left(0, \sigma\big(\mathcal{H}_{\mathrm{BdG},E}(\psi^{(s)})\big)\right) \ge g_* > 0
\tag{4.1}
$$
*(on the half-space $\ell^2$ space, where the extended $U(1)$ Goldstone vector $\Phi_0 = (i\psi^{(s)}, -i\bar\psi^{(s)})^T \notin \ell^2(\Lambda_E)$ is NOT an $\ell^2$-eigenvalue; on a finite sample of length $L_1$, restrict to the $\ell^2$-orthogonal complement $\Phi_0^\perp$ via a real gauge fixing).*
*Then:*
1. *There exists a unique local half-space stationary branch $\psi_{*,E} = \Pi\psi_{*,B} + \phi^{(1)}$ solving $F_E(\psi_{*,E}) = \mu\psi_{*,E}$.*
2. *The boundary relaxation decays exponentially into the bulk:*
   $$
   \big|\psi_{*,E}(x_1, x_\parallel) - \psi_{*,B}(x_1, x_\parallel)\big| \le C e^{-\kappa x_1} \qquad (\forall x_1 \ge 0),
   \tag{4.2}
   $$
   *for every $\kappa \in (0, \eta_{\max}(g_*))$, where $\eta_{\max}(g_*) > 0$ is given by Lemma 4.1.*
3. *Conversely, along any smooth parameter path (e.g., varying a boundary potential $V_{\mathrm{edge}}$ or boundary Kerr coupling $g_{\mathrm{edge}}$), failure of continuation of $\psi_{*,E}$ requires $\mathrm{dist}(0, \sigma(\mathcal{H}_{\mathrm{BdG},E}(\psi_{*,E}))) \to 0$, generically via a codimension-1 **boundary saddle-node (fold) bifurcation** at which a localized non-gauge zero mode enters $\ker\mathcal{H}_{\mathrm{BdG},E}$.*

*Proof.* First note why the $U(1)$ Goldstone vector $\Phi_0 = (i\psi_{*,E}, -i\bar\psi_{*,E})^T$ does not obstruct $\ell^2$-invertibility on the infinite half-space $\Lambda_E$: because $\psi_{*,B}$ is extended with $\liminf_{|x|\to\infty} |\psi_{*,B}(x)| > 0$, $\Phi_0 \notin \ell^2(\Lambda_E)$. On $\ell^2(\Lambda_E)$, $0 \in \sigma_{\mathrm{ess}}(\mathcal{H}_{\mathrm{BdG},E})$ occurs if the bulk acoustic branch touches $\omega = 0$ at $k = 0$; however, in any symmetry sector fixing a real stationary background (such as $\psi_{*,B}$ real or $(\mathrm{i}a_x, b_x)$ real as in Models 1–2), the phase-Goldstone mode is purely imaginary ($L_- \psi_* = 0$) whereas the real-amplitude relaxation $\phi \in \mathcal{X}_\eta^{\mathrm{real}}$ sees ONLY the strictly gapped **amplitude (Higgs) Hessian** $L_+ := A + B$ (with $\sigma(L_+) \ge g_+ > 0$ strictly bounded away from $0$, since $B \neq 0$ gaps the amplitude mode at $k=0$ by $2gI_0 > 0$!!). Let us record this crucial physical fact: for repulsive Kerr condensates, the phase operator $L_- = A - B$ is gapless at $k=0$ ($L_- \psi_{*,B} = 0$), whereas the amplitude operator $L_+ = A + B$ satisfies $L_+ \ge g_+ I > 0$ with $g_+ > 0$!
On the invariant real relaxation subspace $\mathcal{X}_\eta^{\mathrm{real}}$ (or whenever the full $\mathcal{H}_{\mathrm{BdG},E}$ is gapped, e.g., under weak coherent detuning), Lemma 4.1 shows that $D_\phi G(s, \phi^{(s)})^{-1}$ is bounded on $\mathcal{X}_\eta^{\mathrm{real}}$ for $\eta < \eta_{\max}(g_*)$ with norm $\le 2 g_*^{-1}$. Since the boundary truncation source $r_0$ has compact support in $0 \le x_1 < R$, $r_0 \in \mathcal{X}_\eta^{\mathrm{real}}$ for every $\eta > 0$. By the Implicit Function Theorem in the Banach space $\mathcal{X}_\eta^{\mathrm{real}}$ (resp. the Banach–space Newton–Kantorovich theorem when $2\beta_\eta^2 L_{D,\eta} \|r_0\|_\eta < 1$), the solution $\phi^{(s)}$ satisfies $\phi^{(s)} \in \mathcal{X}_\eta^{\mathrm{real}}$ for all $s \in [0, 1]$, and $\ell^\infty \hookrightarrow \ell^2$ implies $|\phi^{(1)}(x_1)| \le \|\phi^{(1)}\|_\eta e^{-\eta x_1}$, establishing (4.2). Part 3 follows immediately from the Implicit Function Theorem: if $\inf \sigma(L_+) > 0$ (or $\mathrm{dist}(0, \sigma(\mathcal{H}_{\mathrm{BdG},E})) > 0$), the branch continues uniquely; loss of existence along a smooth path therefore forces $0 \in \sigma(\mathcal{H}_{\mathrm{BdG},E})$, which for a generic one-parameter family of gradient maps $\nabla_{\bar\psi}\mathcal{G}_\mu = 0$ is a quadratic fold (saddle-node) bifurcation. $\square$

---

## 5. Real-Space Symplectic / Krein Bulk–Edge Correspondence (Theorems 2 and 2')

We now prove our central bulk–edge correspondence theorems, covering **arbitrary spatially varying bulk stationary states** and **arbitrary boundary-layer intensity relaxation**, while explicitly overcoming the $U(1)$ Goldstone zero-mode obstruction $0 \in \sigma(\mathcal{H}_{\mathrm{BdG}})$ that prevented direct application of strictly positive bosonic BdG theorems (Peano & Schulz-Baldes 2018, Theorem 6) to autonomous nonlinear photonic lattices.

### 5.1. C$^*$-Algebraic Setup for Spatially Non-Uniform Bulk and Relaxed Boundaries

Following Schulz-Baldes, Kellendonk, & Richter (2000) and Peano & Schulz-Baldes (2018), let $(\Omega, T, \mathbb{Z}^d, \mathbb{P})$ be a compact ergodic dynamical system encoding any periodic, superlattice-modulated, quasiperiodic, or disordered background potential and the associated covariant bulk stationary state $\psi_{*,B;\omega}$. All finite-range covariant operator families on $\ell^2(\mathbb{Z}^d) \otimes \mathbb{C}^{2M}$ generate the crossed-product C$^*$-algebra $\mathcal{A} = C(\Omega)\rtimes \mathbb{Z}^d$, equipped with the trace per unit volume $\mathcal{T}(O) = \int_\Omega \mathbb{P}(d\omega)\,\mathrm{Tr}\,\langle 0|O_\omega|0\rangle$ and noncommutative spatial derivations $\nabla_j O = i[O, X_j]$ on $C^1(\mathcal{A})$.

Half-space operators on $\ell^2(\mathbb{N}_0 \times \mathbb{Z}^{d-1}) \otimes \mathbb{C}^{2M}$ live in the Toeplitz C$^*$-extension $T(\mathcal{A})$ fitting into the short exact sequence
$$
0 \longrightarrow \mathcal{E} \longrightarrow T(\mathcal{A}) \xrightarrow{\;\pi\;} \mathcal{A} \longrightarrow 0,
\tag{5.1}
$$
where $\pi(\Pi O \Pi^* + \widetilde{O}) = O$ and the edge ideal $\mathcal{E} = \ker\pi$ is the norm-closure of finite-width boundary-strip operators covariant along the boundary $\mathbb{Z}^{d-1}$, equipped with the boundary trace $\widehat{\mathcal{T}}(\widetilde{O}) = \mathbb{E}\sum_{x_1 \ge 0} \mathrm{Tr}\,\langle (x_1, 0_\parallel)|\widetilde{O}_\omega|(x_1, 0_\parallel)\rangle$.

### 5.2. Three Core Lemmas Overcoming the $U(1)$ Goldstone Obstruction

**Lemma 5.1 (Jacobson Spectral Equivalence for Positive-Semidefinite Hessians).** *Let $\mathcal{H} = \mathcal{H}^\dagger \succeq 0$ be any bounded positive-semidefinite operator on a Hilbert space $\mathcal{K}$ and let $J = J^\dagger$, $J^2 = I$. Set $\mathcal{L} := J\mathcal{H}$ and $G := \mathcal{H}^{1/2} J \mathcal{H}^{1/2} = G^\dagger$. Then:*
1. $\sigma(\mathcal{L})\setminus\{0\} = \sigma(G)\setminus\{0\} \subset \mathbb{R}\setminus\{0\}$, *so $\sigma(\mathcal{L}) \subset \mathbb{R}$ (complete spectral stability, even when $0 \in \sigma(\mathcal{H})$).*
2. *Every nonzero eigenvalue $\omega \in \sigma_p(\mathcal{L})\setminus\{0\}$ is semisimple and has definite Krein signature $\mathrm{sgn}\,\langle \Phi, J\Phi\rangle = \mathrm{sgn}(\omega)$.*
3. *For any isolated compact spectral subset $\Sigma \subset \sigma(\mathcal{L})\cap (0, \infty)$ enclosed by a positively oriented contour $\Gamma \subset \mathbb{C}\setminus(\sigma(\mathcal{L})\cup\{0\})$, the spectral Riesz idempotent $Q_\Sigma := \oint_\Gamma \frac{dz}{2\pi i}(zI - \mathcal{L})^{-1}$ and the orthogonal spectral projection $P_\Sigma := \chi_\Sigma(G)$ are intertwined by*
   $$
   \mathcal{H}^{1/2} Q_\Sigma = P_\Sigma \mathcal{H}^{1/2}, \qquad Q_\Sigma = J \mathcal{H}^{1/2} G_\Sigma^{-1} P_\Sigma \mathcal{H}^{1/2},
   \tag{5.2}
   $$
   *where $G_\Sigma^{-1}$ is the bounded inverse of $G|_{\mathrm{ran}\,P_\Sigma}$ (strictly nonzero since $0 \notin \Sigma$).*

*Proof.* (1) Jacobson's Lemma states that for any two bounded operators $X, Y \in \mathcal{B}(\mathcal{K})$, $\sigma(XY)\setminus\{0\} = \sigma(YX)\setminus\{0\}$ (via the explicit resolvent identity $(zI - YX)^{-1} = z^{-1}(I + Y(zI - XY)^{-1}X)$ for $z \neq 0$). Taking $X = J\mathcal{H}^{1/2}$ and $Y = \mathcal{H}^{1/2}$ gives $XY = J\mathcal{H} = \mathcal{L}$ and $YX = \mathcal{H}^{1/2}J\mathcal{H}^{1/2} = G$. Since $G = G^\dagger$ is self-adjoint, $\sigma(G) \subset \mathbb{R}$, hence $\sigma(\mathcal{L}) \subset \mathbb{R}$.
(2) If $\mathcal{L}\Phi = \omega\Phi$ with $\omega \neq 0$, then $G(\mathcal{H}^{1/2}\Phi) = \omega(\mathcal{H}^{1/2}\Phi)$, and $\mathcal{H}^{1/2}\Phi \neq 0$ (else $\mathcal{H}\Phi = 0 \implies \omega\Phi = 0$). By (2.10), $\omega\langle\Phi, J\Phi\rangle = \langle\Phi, \mathcal{H}\Phi\rangle = \|\mathcal{H}^{1/2}\Phi\|^2 > 0$, so $\mathrm{sgn}\,\langle\Phi, J\Phi\rangle = \mathrm{sgn}(\omega)$. If $(\mathcal{L} - \omega I)^2 \Psi = 0$, then $(G - \omega I)^2(\mathcal{H}^{1/2}\Psi) = 0$; by self-adjointness of $G$, $(G - \omega I)(\mathcal{H}^{1/2}\Psi) = 0$, whence $\mathcal{H}(\mathcal{L} - \omega I)\Psi = \mathcal{H}^{1/2}(G - \omega I)\mathcal{H}^{1/2}\Psi = 0$, so $J\mathcal{H}(\mathcal{L}-\omega I)\Psi = \mathcal{L}(\mathcal{L}-\omega I)\Psi = 0$; since $\mathcal{L}(\mathcal{L}-\omega I)\Psi = \omega(\mathcal{L}-\omega I)\Psi$, $\omega \neq 0$ forces $(\mathcal{L}-\omega I)\Psi = 0$, proving semisimplicity.
(3) From the explicit resolvent identity $(zI - G)^{-1}\mathcal{H}^{1/2} = \mathcal{H}^{1/2}(zI - \mathcal{L})^{-1}$ for $z \neq 0$, contour integration over $\Gamma$ immediately gives $P_\Sigma \mathcal{H}^{1/2} = \mathcal{H}^{1/2} Q_\Sigma$. Moreover, on $\mathrm{ran}\,Q_\Sigma$, $\mathcal{L} Q_\Sigma = J\mathcal{H}^{1/2} (\mathcal{H}^{1/2} Q_\Sigma) = J\mathcal{H}^{1/2} P_\Sigma \mathcal{H}^{1/2}$; multiplying on the left by $(\mathcal{L}|_{\mathrm{ran}\,Q_\Sigma})^{-1}$ and using $P_\Sigma G = G P_\Sigma$ yields the second identity in (5.2). $\square$

**Lemma 5.2 (Toeplitz Ideal Invariance Under Arbitrary Boundary Relaxation).** *Let $\psi_{*,B}$ be a covariant bulk stationary state with $\mathcal{H}_B := \mathcal{H}_{\mathrm{BdG},B}(\psi_{*,B}) \in \mathcal{A}$, $\mathcal{H}_B \succeq 0$, and let $\psi_{*,E}$ be ANY bulk-asymptotic half-space stationary state satisfying (2.4) with $\mathcal{H}_E := \mathcal{H}_{\mathrm{BdG},E}(\psi_{*,E}) \succeq 0$. Then:*
$$
\mathcal{H}_E - \Pi \mathcal{H}_B \Pi^* \in \mathcal{E}, \qquad \mathcal{H}_E^{1/2} - \Pi \mathcal{H}_B^{1/2}\Pi^* \in \mathcal{E}, \qquad G_E - \Pi G_B \Pi^* \in \mathcal{E},
\tag{5.3}
$$
*where $G_B = \mathcal{H}_B^{1/2} J \mathcal{H}_B^{1/2} \in \mathcal{A}$ and $G_E = \mathcal{H}_E^{1/2} J \mathcal{H}_E^{1/2} \in T(\mathcal{A})$.*

*Proof.* Because $\mathcal{U}_x \in C^3$ has uniformly bounded third derivatives on bounded sets and has finite range $R$, each matrix element of $\mathcal{H}_E - \Pi \mathcal{H}_B \Pi^*$ with $|x - y| \le R$ is bounded by $C \sup_{|z - x| \le R} |\psi_{*,E}(z) - \psi_{*,B}(z)|$ for $x_1 \ge R$, which vanishes uniformly in $x_\parallel$ as $x_1 \to \infty$ by (2.4). Cutting off at strip width $W$ gives a sequence of finite-strip covariant operators converging to $\mathcal{H}_E - \Pi \mathcal{H}_B \Pi^*$ in operator norm as $W \to \infty$; hence $\mathcal{H}_E \in T(\mathcal{A})$ and $\pi(\mathcal{H}_E) = \mathcal{H}_B$, i.e., $\mathcal{H}_E - \Pi \mathcal{H}_B \Pi^* \in \ker\pi = \mathcal{E}$.
Now set $M := \max(\|\mathcal{H}_B\|, \|\mathcal{H}_E\|)$. Because $\pi : T(\mathcal{A}) \to \mathcal{A}$ is a continuous $*$-homomorphism of C$^*$-algebras, it commutes with continuous functional calculus on $[0, M]$ (by Weierstrass uniform polynomial approximation of $t \mapsto \sqrt{t}$ on $[0, M]$—importantly requiring **no** strict positivity at $t = 0$!). Therefore $\pi(\mathcal{H}_E^{1/2}) = (\pi(\mathcal{H}_E))^{1/2} = \mathcal{H}_B^{1/2}$, and $\pi(G_E) = \pi(\mathcal{H}_E^{1/2})\,J\,\pi(\mathcal{H}_E^{1/2}) = G_B$, proving all three inclusions in (5.3). $\square$

**Lemma 5.3 ($\varepsilon$-Regularization and Homotopy Invariance of $C_{\mathrm{Krein}}(I_{\mathrm{gap}})$).** *Assume $d=2$, $\mathcal{H}_B \succeq 0$, and let $I_{\mathrm{gap}} = (\omega_-, \omega_+) \subset (0, \infty)$ be an open spectral gap of $\mathcal{L}_B = J\mathcal{H}_B$ (so $\omega_- > 0$ and $\sigma(\mathcal{L}_B) \cap I_{\mathrm{gap}} = \emptyset$). Define $\mathcal{H}_{B,\varepsilon} := \mathcal{H}_B + \varepsilon I$, $\mathcal{L}_{B,\varepsilon} := J\mathcal{H}_{B,\varepsilon}$, and $G_{B,\varepsilon} := \mathcal{H}_{B,\varepsilon}^{1/2} J \mathcal{H}_{B,\varepsilon}^{1/2}$ for $\varepsilon \ge 0$, and let $Q_{\mathrm{above}}(\varepsilon) := \chi_{(\omega_+,\infty)}(\mathcal{L}_{B,\varepsilon})$ and $P_{\mathrm{above}}(\varepsilon) := \chi_{(\omega_+,\infty)}(G_{B,\varepsilon})$ denote the spectral projections onto all bulk bands strictly above the gap $I_{\mathrm{gap}}$. Then there exists $\varepsilon_0 > 0$ such that for all $\varepsilon \in [0, \varepsilon_0]$:*
1. *The gap $(\omega_- + \delta, \omega_+ - \delta)$ remains open for $\mathcal{L}_{B,\varepsilon}$ (for $\delta = \frac{1}{4}(\omega_+ - \omega_-)$).*
2. *For every $\varepsilon \in (0, \varepsilon_0]$, the noncommutative Chern number $\mathrm{Ch}(Q) := 2\pi i\,\mathcal{T}(Q[\nabla_1 Q, \nabla_2 Q])$ satisfies*
   $$
   C_{\mathrm{Krein}}(I_{\mathrm{gap}}) := \mathrm{Ch}\big(Q_{\mathrm{above}}(0)\big) = \mathrm{Ch}\big(Q_{\mathrm{above}}(\varepsilon)\big) = \mathrm{Ch}\big(P_{\mathrm{above}}(\varepsilon)\big) \in \mathbb{Z}
   \tag{5.4}
   $$
   *(and equals $\mathrm{Ch}(P_{\mathrm{above}}(0))$ whenever $P_{\mathrm{above}}(0) \in C^1(\mathcal{A})$, e.g., when $0 \notin \sigma(\mathcal{H}_B)$).*
3. *For the half-space operator $G_{E,\varepsilon} := \mathcal{H}_{E,\varepsilon}^{1/2} J \mathcal{H}_{E,\varepsilon}^{1/2}$ with $\mathcal{H}_{E,\varepsilon} = \mathcal{H}_E + \varepsilon I$, we have the uniform norm bound*
   $$
   \|G_{E,\varepsilon} - G_E\| \le 2\sqrt{\varepsilon}\big(\|\mathcal{H}_E\|^{1/2} + \sqrt{\varepsilon}\big) \xrightarrow{\;\varepsilon \downarrow 0\;} 0.
   \tag{5.5}
   $$

*Proof.* Because $0 \le \sqrt{t+\varepsilon} - \sqrt{t} \le \sqrt{\varepsilon}$ for all $t \ge 0$, functional calculus yields $\|\mathcal{H}_{E,\varepsilon}^{1/2} - \mathcal{H}_E^{1/2}\| \le \sqrt{\varepsilon}$, from which $\|G_{E,\varepsilon} - G_E\| \le \|\mathcal{H}_{E,\varepsilon}^{1/2} - \mathcal{H}_E^{1/2}\|\,(\|\mathcal{H}_{E,\varepsilon}^{1/2}\| + \|\mathcal{H}_E^{1/2}\|)$ immediately gives (5.5) (and likewise $\|G_{B,\varepsilon} - G_B\| \to 0$ and $\|\mathcal{L}_{B,\varepsilon} - \mathcal{L}_B\| = \varepsilon \to 0$). By resolvent norm continuity along a fixed closed contour $\Gamma_{\mathrm{above}} \subset \{\mathrm{Re}\,z > \omega_+ - \delta\}$ enclosing $\sigma(\mathcal{L}_B) \cap (\omega_+, \infty)$ (strictly avoiding $z = 0$), the family $Q_{\mathrm{above}}(\varepsilon) = \oint_{\Gamma_{\mathrm{above}}} \frac{dz}{2\pi i}(zI - \mathcal{L}_{B,\varepsilon})^{-1}$ depends continuously in $C^1(\mathcal{A})$ on $\varepsilon \in [0, \varepsilon_0]$, because $\mathcal{L}_{B,\varepsilon} = J(\mathcal{H}_B + \varepsilon I) \in C^1(\mathcal{A})$ is affine in $\varepsilon$ with no square-root singularity at $\varepsilon = 0$. Homotopy invariance of the Chern number of idempotents in $C^1(\mathcal{A})$ (Peano & Schulz-Baldes 2018, Propositions 4 & 7) therefore yields $\mathrm{Ch}(Q_{\mathrm{above}}(0)) = \mathrm{Ch}(Q_{\mathrm{above}}(\varepsilon)) \in \mathbb{Z}$ for all $\varepsilon \in [0, \varepsilon_0]$. For every strictly positive $\varepsilon \in (0, \varepsilon_0]$, $\mathcal{H}_{B,\varepsilon} \ge \varepsilon I > 0$ makes $t \mapsto \sqrt{t}$ smooth on $\sigma(\mathcal{H}_{B,\varepsilon})$, so $M_\varepsilon := \mathcal{H}_{B,\varepsilon}^{1/2} \in C^1(\mathcal{A})$ is smoothly invertible in $C^1(\mathcal{A})$ and $P_{\mathrm{above}}(\varepsilon) = M_\varepsilon Q_{\mathrm{above}}(\varepsilon) M_\varepsilon^{-1} \in C^1(\mathcal{A})$ is similar to $Q_{\mathrm{above}}(\varepsilon)$ in $C^1(\mathcal{A})$; similarity invariance of $\mathrm{Ch}$ (Peano & Schulz-Baldes 2018, Proposition 4) gives $\mathrm{Ch}(P_{\mathrm{above}}(\varepsilon)) = \mathrm{Ch}(Q_{\mathrm{above}}(\varepsilon))$, proving (5.4) without needing $C^1$-regularity of $G_B$ at the Goldstone point $0 \in \sigma(\mathcal{H}_B)$. (Whenever $P_{\mathrm{above}}(0) \in C^1(\mathcal{A})$, taking $\varepsilon \downarrow 0$ yields $\mathrm{Ch}(P_{\mathrm{above}}(0)) = C_{\mathrm{Krein}}(I_{\mathrm{gap}})$; on a finite $L_1 \times L_2$ torus, operator-norm convergence $\|P_{\mathrm{above}}(\varepsilon) - P_{\mathrm{above}}(0)\| \to 0$ alone already preserves the discrete Krein–Bott index.) $\square$

### 5.3. Main 2D Bulk–Edge Theorem

**Theorem 2 (2D Real-Space Krein Bulk–Edge Correspondence Under Spatially Varying & Boundary-Relaxed States).** *Let $d = 2$ and let $\psi_{*,B}$ be any covariant bounded bulk stationary state (possibly spatially non-uniform or disordered) of a photonic lattice in $\mathfrak{L}_{\mathrm{phot}}$, and let $\psi_{*,E}$ be any bulk-asymptotic half-space stationary state satisfying (2.4). Assume:*
1. *(Bulk and boundary Krein definiteness / thermodynamic stability)* $\mathcal{H}_{\mathrm{BdG},B}(\psi_{*,B}) \succeq 0$ *and* $\mathcal{H}_{\mathrm{BdG},E}(\psi_{*,E}) \succeq 0$.
2. *(Open positive-frequency bulk BdG gap)* $I_{\mathrm{gap}} = (\omega_-, \omega_+) \subset (0, \infty)$ *satisfies* $\sigma(\mathcal{L}_{\mathrm{BdG},B}(\psi_{*,B})) \cap I_{\mathrm{gap}} = \emptyset$.

*Then:*
1. *(Complete dynamical stability)* $\sigma(\mathcal{L}_{\mathrm{BdG},E}(\psi_{*,E})) \subset \mathbb{R}$, *with every nonzero mode semisimple and having definite Krein signature $\mathrm{sgn}(\omega)$ (zero bulk or edge modulational/Krein instabilities).*
2. *(Gap-filling topological edge spectrum)* *If $C_{\mathrm{Krein}}(I_{\mathrm{gap}}) := \mathrm{Ch}(Q_{\mathrm{above}}) \neq 0$, then the ENTIRE bulk gap is filled by dynamically stable, positive-Krein boundary spectrum:*
   $$
   I_{\mathrm{gap}} \subseteq \sigma\big(\mathcal{L}_{\mathrm{BdG},E}(\psi_{*,E})\big) \subset \mathbb{R}.
   \tag{5.6}
   $$
3. *(Quantized chiral edge current and spectral flow)* *For every regularized operator $\mathcal{L}_{E,\varepsilon} = J(\mathcal{H}_{\mathrm{BdG},E} + \varepsilon I)$ ($\varepsilon \in (0, \varepsilon_0]$) and every smooth unit-integral function $g \in C_c^\infty((\omega_- + \delta, \omega_+ - \delta))$,*
   $$
   \frac{1}{2\pi}\,\widehat{\mathcal{T}}\!\big(g(\mathcal{L}_{E,\varepsilon})\,\nabla_2 \mathcal{L}_{E,\varepsilon}\big) = +C_{\mathrm{Krein}}(I_{\mathrm{gap}}) \in \mathbb{Z}.
   \tag{5.7}
   $$
   *In particular, when the background and boundary are translation-invariant (or periodic) along $x_2$, for every $k_2$ away from isolated Goldstone momenta ($k_2 \neq 0$) $\mathcal{H}_{\mathrm{BdG},E}(k_2) \succ 0$ is strictly positive definite, and the signed chiral spectral flow of left-edge Bogoliubov bands across any $\omega_0 \in I_{\mathrm{gap}}$ equals*
   $$
   \mathcal{N}_{\mathrm{edge}}(\omega_0) = C_{\mathrm{Krein}}(I_{\mathrm{gap}}) \in \mathbb{Z},
   \tag{5.8}
   $$
   *strictly independent of the spatial profile and amplitude of the boundary intensity relaxation $\psi_{*,E} - \Pi\psi_{*,B}$.*

*Proof.* Part 1 follows immediately from Lemma 5.1 applied to $\mathcal{H}_E \succeq 0$. For Parts 2–3, fix $\varepsilon \in (0, \varepsilon_0]$ from Lemma 5.3. Since $\mathcal{H}_{B,\varepsilon} \ge \varepsilon I > 0$ and $\mathcal{H}_{E,\varepsilon} \ge \varepsilon I > 0$ are strictly positive and $\mathcal{H}_{E,\varepsilon} - \Pi\mathcal{H}_{B,\varepsilon}\Pi^* = \mathcal{H}_E - \Pi\mathcal{H}_B\Pi^* \in \mathcal{E}$ (Lemma 5.2), $t \mapsto \sqrt{t}$ can be replaced by a $C^\infty$ function agreeing with $\sqrt{t}$ on $[\varepsilon/2, \|\mathcal{H}_{E,\varepsilon}\|+1]$, so $G_{B,\varepsilon} \in C^1(\mathcal{A})$ and $G_{E,\varepsilon} = \Pi G_{B,\varepsilon}\Pi^* + \widetilde{G}_\varepsilon \in C^1(T(\mathcal{A}))$ with $\widetilde{G}_\varepsilon \in \mathcal{E}$. Applying the self-adjoint Toeplitz K-theoretic bulk–edge theorem (Schulz-Baldes, Kellendonk, & Richter 2000; Peano & Schulz-Baldes 2018, Theorem 6) to the self-adjoint pair $(G_{B,\varepsilon}, G_{E,\varepsilon})$ inside the gap $I_{\mathrm{gap}}$ gives
$$
\frac{1}{2\pi}\,\widehat{\mathcal{T}}\big(g(G_{E,\varepsilon})\nabla_2 G_{E,\varepsilon}\big) = -\sum_{I_j \subset (-\infty, \omega_-]} \mathrm{Ch}\big(P_j(G_{B,\varepsilon})\big) = +\sum_{I_j \subset [\omega_+, \infty)} \mathrm{Ch}\big(P_j(G_{B,\varepsilon})\big) = \mathrm{Ch}\big(P_{\mathrm{above}}(\varepsilon)\big),
$$
where the second equality uses the total-band vanishing $\sum_{\text{all } j} \mathrm{Ch}(P_j) = \mathrm{Ch}(I) = 0$ (which bypasses the zero-energy region entirely by summing strictly above the gap!). Since $G_{E,\varepsilon} = M_{E,\varepsilon}\mathcal{L}_{E,\varepsilon} M_{E,\varepsilon}^{-1}$ with $M_{E,\varepsilon} = \mathcal{H}_{E,\varepsilon}^{1/2} \in C^1(T(\mathcal{A}))$ invertible, cyclicity of $\widehat{\mathcal{T}}$ gives $\widehat{\mathcal{T}}(g(G_{E,\varepsilon})\nabla_2 G_{E,\varepsilon}) = \widehat{\mathcal{T}}(g(\mathcal{L}_{E,\varepsilon})\nabla_2 \mathcal{L}_{E,\varepsilon})$, which together with Lemma 5.3 proves (5.7).

To deduce (5.6) at the **exact** $\varepsilon = 0$ Goldstone-mode operator $\mathcal{L}_E$, suppose $C_{\mathrm{Krein}}(I_{\mathrm{gap}}) \neq 0$ and pick any $\omega_0 \in I_{\mathrm{gap}}$. For every $r > 0$ small enough that $[\omega_0 - r, \omega_0 + r] \subset (\omega_- + \delta, \omega_+ - \delta)$, choose $g \in C_c^\infty((\omega_0 - r, \omega_0 + r))$ with $\int g = 1$. By (5.7), $g(G_{E,\varepsilon}) \neq 0$ for all $\varepsilon \in (0, \varepsilon_0]$, hence $\sigma(G_{E,\varepsilon}) \cap (\omega_0 - r, \omega_0 + r) \neq \emptyset$. Since $G_{E,\varepsilon}$ and $G_E$ are self-adjoint, $\mathrm{dist}(\omega_0, \sigma(G_E)) \le r + \|G_{E,\varepsilon} - G_E\|$. Letting $\varepsilon \downarrow 0$ via (5.5) and then $r \downarrow 0$ yields $\omega_0 \in \sigma(G_E) \setminus \{0\} = \sigma(\mathcal{L}_E) \setminus \{0\}$, proving (5.6). In the $x_2$-periodic case, the compact-resolvent discrete edge eigenvalues $\omega_\alpha(k_2; \varepsilon)$ of $G_{E,\varepsilon}(k_2)$ converge uniformly to those of $G_E(k_2)$ as $\varepsilon \downarrow 0$ by Weyl's inequality $|\omega_\alpha(k_2;\varepsilon) - \omega_\alpha(k_2;0)| \le \|G_{E,\varepsilon} - G_E\| = O(\sqrt{\varepsilon})$, preserving the integer spectral flow (5.8). $\square$

**Remark 5.1 (Finite-Size Real-Space Krein–Bott Index for Spatially Non-Uniform / Disordered States).** On a finite $L_1 \times L_2$ periodic torus hosting a spatially non-uniform or disordered stationary state $\psi_{*,B}(x,y)$ with $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ and open positive gap $I_{\mathrm{gap}}$, let $V_{\mathrm{above}}$ be an orthonormal matrix spanning $\mathrm{ran}\,P_{\mathrm{above}}(G_B)$ and define projected torus position unitaries $U_j := V_{\mathrm{above}}^\dagger e^{2\pi i \hat X_j / L_j} V_{\mathrm{above}}$ ($j = 1, 2$). The real-space **Krein–Bott index**
$$
\mathrm{Bott}_{\mathrm{Krein}}(I_{\mathrm{gap}}) := \frac{1}{2\pi}\,\mathrm{Im}\,\mathrm{Tr}\log\!\big(U_1 U_2 U_1^\dagger U_2^\dagger\big) \in \mathbb{Z}
\tag{5.9}
$$
is strictly integer-quantized whenever $\det(U_1 U_2 U_1^\dagger U_2^\dagger) \neq 0$ and converges to $C_{\mathrm{Krein}}(I_{\mathrm{gap}})$ as $L_1, L_2 \to \infty$ (without requiring Bloch momentum or spatially uniform intensity; verified to 10 digits in Test 5 on a disordered 2D nonlinear state with 75.2% bulk intensity variation).

### 5.4. 1D Inversion-Protected and Chiral Symplectic Bulk–Edge Correspondence (Theorem 2')

**Theorem 2' (1D Inversion-Protected Krein–Zak / Krein–Resta Correspondence).** *Let $d = 1$ and suppose a lattice in $\mathfrak{L}_{\mathrm{phot}}$ and its bulk stationary state $\psi_{*,B}$ are invariant under spatial inversion $\mathcal{P}$ ($\mathcal{P}^2 = I$, $[\mathcal{P}, J] = 0$, $\mathcal{P} X \mathcal{P}^{-1} = -X$ around a unit-cell center) with $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ and an open positive-frequency gap $I_{\mathrm{gap}} = (\omega_-, \omega_+) \subset (0, \infty)$ separating $N_+$ positive Bogoliubov bands above $I_{\mathrm{gap}}$. Then:*
1. *The Hermitianized operator $G_B = \mathcal{H}_B^{1/2} J \mathcal{H}_B^{1/2}$ commutes with $\mathcal{P}$: $\mathcal{P} G_B \mathcal{P}^{-1} = G_B$. For a periodic bulk state, the Krein–Zak phase of the bands above $I_{\mathrm{gap}}$,*
   $$
   \gamma_{\mathrm{Krein-Zak}} := i \int_{-\pi}^{\pi} dk\,\mathrm{Tr}\big(U_{\mathrm{above}}(k)^\dagger J \partial_k U_{\mathrm{above}}(k)\big) = i \int_{-\pi}^{\pi} dk\,\mathrm{Tr}\big(\widetilde{U}_{\mathrm{above}}(k)^\dagger \partial_k \widetilde{U}_{\mathrm{above}}(k)\big) \pmod{2\pi}
   \tag{5.10}
   $$
   *(where $\widetilde{U}_{\mathrm{above}} = \mathcal{H}_B^{1/2} U_{\mathrm{above}} \Omega^{-1/2}$ are the orthonormal eigenstates of $G_B(k)$), is $\mathbb{Z}_2$-quantized to $\{0, \pi\} \pmod{2\pi}$ and obeys the parity product formula $e^{i\gamma_{\mathrm{Krein-Zak}}} = \prod_{n \in \mathrm{above}} \xi_n(0)\xi_n(\pi) \in \{+1, -1\}$.*
2. *For any inversion-symmetric spatially modulated (non-uniform) bulk stationary state on a periodic ring of $L$ cells, the real-space Krein–Resta polarization*
   $$
   P_{\mathrm{Krein}} := \frac{1}{2\pi}\,\mathrm{Im}\log\det\!\Big(V_{\mathrm{above}}^\dagger e^{2\pi i (\hat X - \bar x_0)/L} V_{\mathrm{above}}\Big) \in \left\{0, \tfrac{1}{2}\right\} \pmod 1 \qquad \Big(\bar x_0 := \tfrac{L-1}{2}\Big)
   \tag{5.11}
   $$
   *is strictly quantized and equals $\gamma_{\mathrm{Krein-Zak}}/(2\pi) \pmod 1$ in the periodic limit.*
3. *On an inversion-symmetric open chain with bulk-asymptotic stationary state $\psi_{*,E}$ preserving $\mathcal{P}\psi_{*,E} = \pm\psi_{*,E}$ and $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$, a nontrivial polarization $P_{\mathrm{Krein}} = \frac{1}{2}$ predicts a pair of exponentially edge-localized, positive-Krein, dynamically stable ($\mathrm{Im}\,\omega = 0$) Bogoliubov edge modes (modulo boundary-defect shifts pushing a mode into the bulk continuum, which are prevented if the boundary-layer perturbation respects the gap).*

*Proof.* Since $[\mathcal{P}, \mathcal{H}_B] = 0$ and $[\mathcal{P}, J] = 0$, $\mathcal{P}$ commutes with $\mathcal{H}_B^{1/2}$ and thus with $G_B$. The unitary correspondence $\widetilde{u}_n(k) = \omega_n(k)^{-1/2} \mathcal{H}_B(k)^{1/2} u_n(k)$ (valid for $\omega_n(k) > \omega_+ > 0$) maps $J$-orthonormal eigenstates of $\mathcal{L}_B(k)$ onto Euclidean-orthonormal eigenstates of $G_B(k)$: indeed, $\langle \widetilde{u}_m, \widetilde{u}_n\rangle = (\omega_m\omega_n)^{-1/2}\langle u_m, \mathcal{H}_B u_n\rangle = (\omega_n/\omega_m)^{1/2}\langle u_m, J u_n\rangle = \delta_{mn}$, and the Berry connection coincides up to the exact derivative $\frac{i}{2}\partial_k \ln\omega_n(k)$ whose integral over $\mathbb{S}^1$ vanishes. Inversion symmetry $\mathcal{P} G_B(k) \mathcal{P}^{-1} = G_B(-k)$ reverses $k \mapsto -k$, forcing $\gamma_{\mathrm{Krein-Zak}} \equiv -\gamma_{\mathrm{Krein-Zak}} \pmod{2\pi}$, i.e., $\gamma_{\mathrm{Krein-Zak}} \in \{0, \pi\}$, and standard Fu–Kane parity counting on $G_B(k)$ gives $e^{i\gamma_{\mathrm{Krein-Zak}}} = \prod \xi_n(0)\xi_n(\pi)$. In real space, $\mathcal{P}(\hat X - \bar x_0)\mathcal{P}^{-1} = -(\hat X - \bar x_0)$ forces $\det(V_{\mathrm{above}}^\dagger e^{2\pi i(\hat X-\bar x_0)/L} V_{\mathrm{above}}) \in \mathbb{R}\setminus\{0\}$, quantizing $P_{\mathrm{Krein}} \in \{0, \frac{1}{2}\}$. On the open chain with $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$, Lemma 5.1 guarantees $\sigma(\mathcal{L}_{\mathrm{BdG},E}) \subset \mathbb{R}$, and the Wannier-center obstruction $P_{\mathrm{Krein}} = \frac{1}{2}$ forces an anomaly of one edge-localized positive-Krein state per open end (as in standard inversion-protected SSH insulators applied to $G_E$). $\square$

**Remark 5.2 (Structural Obstruction for Unshifted 1D Chiral Symmetry Around $\omega = 0$).** If a 1D BdG operator possesses an unshifted sublattice chiral symmetry $\Gamma \mathcal{L}_{\mathrm{BdG}}\Gamma = -\mathcal{L}_{\mathrm{BdG}}$ with $[\Gamma, J] = 0$ (Peano & Schulz-Baldes 2018, §3), then $\Gamma \mathcal{H}_{\mathrm{BdG}}\Gamma = -\mathcal{H}_{\mathrm{BdG}}$, so $\sigma(\mathcal{H}_{\mathrm{BdG}}) = -\sigma(\mathcal{H}_{\mathrm{BdG}})$ is **necessarily indefinite** (never $\succeq 0$ unless $\mathcal{H}_{\mathrm{BdG}} = 0$). Although the winding number $\mathrm{Wind}(Q) = i\mathcal{T}(Q^{-1}\nabla_1 Q) \in \mathbb{Z}$ still predicts edge states near $\omega = 0$, any nonzero pairing $B(\psi_*)$ generically induces a tangent-bifurcation Krein instability ($\omega = \pm i\gamma$) at $\omega = 0$ (Peano & Schulz-Baldes 2018, Proposition 8). Consequently, in conservative photonic lattices, **thermodynamically stable ($\mathcal{H}_{\mathrm{BdG}} \succeq 0$) nonlinearity-induced phases naturally inhabit positive-frequency gaps $I_{\mathrm{gap}} \subset (0, \infty)$** (2D Krein–Chern class A or 1D inversion-protected Krein–Zak/Resta class).

---

## 6. Boundary Dynamical Stability, Hamilton–Krein Index, and Minimal Additional Data (Theorems 3 and 4)

What happens when $\mathcal{H}_{\mathrm{BdG},E}(\psi_{*,E})$ is **not** positive semidefinite—either because boundary relaxation creates localized negative Hessian eigenvalues ($n_-(\mathcal{H}_{\mathrm{BdG},E}) > 0$ while $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$), or because the bulk stationary state itself is an excited branch with indefinite $\mathcal{H}_{\mathrm{BdG},B}$? We prove an exact algebraic count of instabilities and extract the minimal additional boundary and stability data.

### 6.1. Finite-Lattice and Periodic-Strip Hamilton–Krein Instability Index Theorem

In this subsection we restrict strictly to **finite lattices** (or **finite-width periodic strips** of width $L_1 < \infty$ at fixed parallel momentum $k_\parallel$), where the Hilbert space is finite-dimensional, $\mathcal{K} = \mathbb{C}^{2N}$, the total optical power $N[\psi] < \infty$ is finite, and the spectrum of $\mathcal{H}$ is discrete. Let $\mathcal{L} = J\mathcal{H}$ be a Real $J$-self-adjoint BdG operator on $\mathcal{K} = \mathbb{C}^{2N}$ with $\mathcal{H} = \mathcal{H}^\dagger$ and $K\overline{\mathcal{H}}K = \mathcal{H}$, $K\overline{\mathcal{L}}K = -\mathcal{L}$ (or without PHS on a finite-width strip at fixed $k_\parallel \neq 0, \pi$, where $\mathcal{L}(k_\parallel) = J\mathcal{H}(k_\parallel)$ is $J$-self-adjoint on $\mathbb{C}^{2 L_1 M}$). Assume $\mathcal{H}$ has $n_-(\mathcal{H}) < \infty$ negative eigenvalues and, on the full finite lattice, its kernel is spanned solely by the $\ell^2$-normalizable $U(1)$ Goldstone mode $\Phi_0 = (i\psi_*, -i\bar\psi_*)^T \in \mathbb{C}^{2N}$ with nondegenerate Vakhitov–Kolokolov slope $dN/d\mu = \langle \Psi_1, \mathcal{H}\Psi_1\rangle \neq 0$ (2.13) (or $\ker\mathcal{H}(k_\parallel) = \{0\}$ at fixed $k_\parallel \neq 0$ on a finite-width strip).

Classify the nonzero eigenvalues of $\mathcal{L}$ (assuming nondegenerate Jordan structure away from $\omega = 0$, or counting with algebraic/Krein multiplicity):
- **$k_r$**: number of purely imaginary eigenvalues $\omega = i\gamma$ with $\gamma > 0$ (exponentially growing modes, paired with $-i\gamma$).
- **$k_c$**: number of open-quadrant complex quartets $\{\omega, \bar\omega, -\omega, -\bar\omega\}$ with $\mathrm{Re}\,\omega > 0, \mathrm{Im}\,\omega > 0$.
- **$k_i^-$**: number of positive real eigenvalues $\omega > 0$ having **negative Krein signature** $\langle \Phi, J\Phi\rangle < 0$ (equivalently negative Hessian energy $\langle \Phi, \mathcal{H}\Phi\rangle = \omega\langle\Phi, J\Phi\rangle < 0$; each pairs by PHS with $-\omega < 0$ having positive Krein signature $\langle K\bar\Phi, J K\bar\Phi\rangle = -\langle\Phi, J\Phi\rangle > 0$ and the *same* negative Hessian energy $\langle K\bar\Phi, \mathcal{H} K\bar\Phi\rangle = \langle\Phi, \mathcal{H}\Phi\rangle < 0$!).
- **$n_0^- := \mathbf{1}_{\{dN/d\mu < 0\}}$**: number of negative eigenvalues of $\mathcal{H}$ restricted to the generalized zero eigenspace $E_0 = \mathrm{span}\{\Phi_0, \Psi_1\}$ (with $n_0^- = 0$ if $\ker\mathcal{H} = \{0\}$).

**Theorem 3 (Hamilton–Krein Instability Index & Fixed-$k_\parallel$ Krein–Pontryagin Identity on Finite Lattices and Periodic Strips).**
1. *(Full real BdG system on a finite lattice)* *Under the finite-dimensional assumptions above (in particular $N[\psi_{*,E}] < \infty$, $\ker\mathcal{H}_{\mathrm{BdG},E} = \mathrm{span}\{\Phi_0\}$, and $dN/d\mu \neq 0$),*
   $$
   k_r + 2 k_c + 2 k_i^- = n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-.
   \tag{6.1}
   $$
2. *(Fixed-$k_\parallel$ complex $J$-self-adjoint block $\mathcal{L}(k_\parallel) = J\mathcal{H}(k_\parallel)$ on a finite-width periodic strip with $\ker\mathcal{H}(k_\parallel) = \{0\}$)* *Let $n_+(\mathcal{L}(k_\parallel))$ be the total algebraic multiplicity of eigenvalues with $\mathrm{Im}\,\omega > 0$ and $n_i^-(\mathcal{L}(k_\parallel))$ be the number of real eigenvalues with negative Hessian energy $\langle \Phi, \mathcal{H}(k_\parallel)\Phi\rangle < 0$. Then*
   $$
   n_+\big(\mathcal{L}(k_\parallel)\big) + n_i^-\big(\mathcal{L}(k_\parallel)\big) = n_-\big(\mathcal{H}(k_\parallel)\big).
   \tag{6.2}
   $$

*Proof.* Decompose $\mathcal{K} = \bigoplus_\alpha E_\alpha$ into $\mathcal{H}$-orthogonal generalized eigenspaces of $\mathcal{L}$ corresponding to conjugate spectral blocks: for any two eigenvalues $\omega_1, \omega_2$ with $\omega_1 \neq \bar\omega_2$, the identity
$$
(\omega_1 - \bar\omega_2)\langle \Phi_2, J\Phi_1\rangle = \langle \Phi_2, J\mathcal{L}\Phi_1\rangle - \langle \mathcal{L}\Phi_2, J\Phi_1\rangle = \langle \Phi_2, \mathcal{H}\Phi_1\rangle - \langle \mathcal{H}\Phi_2, \Phi_1\rangle = 0
$$
shows $\langle \Phi_2, J\Phi_1\rangle = 0$ and therefore $\langle \Phi_2, \mathcal{H}\Phi_1\rangle = \omega_1 \langle\Phi_2, J\Phi_1\rangle = 0$ (and inductively on generalized eigenvectors). Thus the quadratic form $q(\Phi) := \langle \Phi, \mathcal{H}\Phi\rangle$ is **block-diagonal** across the following conjugate-invariant subspaces, so by Sylvester's Law of Inertia, $n_-(\mathcal{H})$ equals the sum of the negative inertia indices $n_-(\mathcal{H}|_{E_\alpha})$ over all blocks:
- **Zero block $E_0 = \mathrm{span}\{\Phi_0, \Psi_1\}$** (when $\ker\mathcal{H} = \mathrm{span}\{\Phi_0\}$): By (2.12)–(2.13), $\mathcal{H}\Phi_0 = 0$ and $\langle \Psi_1, \mathcal{H}\Psi_1\rangle = dN/d\mu \neq 0$, so the $2\times 2$ Gram matrix of $\mathcal{H}|_{E_0}$ is $\mathrm{diag}(0, dN/d\mu)$, contributing exactly $n_-(\mathcal{H}|_{E_0}) = \mathbf{1}_{\{dN/d\mu < 0\}} = n_0^-$.
- **Complex conjugate pair block $E_{\{\omega,\bar\omega\}}$ ($\mathrm{Im}\,\omega > 0$, algebraic multiplicity $m$ each)**: On $E_\omega$, $\omega \neq \bar\omega$ implies $\langle u, \mathcal{H} v\rangle = 0$ for all $u, v \in E_\omega$ (totally isotropic subspace of dimension $m$!), and likewise on $E_{\bar\omega}$. Since $\mathcal{H}$ is nondegenerate on $E_\omega \oplus E_{\bar\omega}$ (as $0 \notin \{\omega, \bar\omega\}$), the Gram matrix of $\mathcal{H}$ on $E_\omega \oplus E_{\bar\omega}$ has the off-diagonal hyperbolic form $\begin{pmatrix} 0 & M \\ M^\dagger & 0 \end{pmatrix}$ with $M \in \mathrm{GL}(m, \mathbb{C})$. Any Hermitian matrix of the form $\begin{pmatrix} 0 & M \\ M^\dagger & 0 \end{pmatrix}$ has **exactly $m$ positive and $m$ negative eigenvalues** (via $\pm\sigma_j(M)$). Hence:
  - In the general complex $J$-self-adjoint case (Part 2), each conjugate pair $\{\omega, \bar\omega\}$ with $\mathrm{Im}\,\omega > 0$ contributes **exactly $m$** to $n_-(\mathcal{H})$, totaling $n_+(\mathcal{L})$.
  - In the PHS-symmetric case (Part 1): a purely imaginary pair $\{+i\gamma, -i\gamma\}$ is its own conjugate pair ($\overline{i\gamma} = -i\gamma$), contributing **$1$** to $n_-(\mathcal{H})$ (total $k_r$); a complex quartet $\{\omega, \bar\omega, -\omega, -\bar\omega\}$ consists of **two** distinct conjugate pairs $\{\omega,\bar\omega\}$ and $\{-\omega,-\bar\omega\}$, contributing **$2$** to $n_-(\mathcal{H})$ (total $2k_c$).
- **Real eigenvalue blocks $E_\omega$ ($\omega \in \mathbb{R}\setminus\{0\}$)**: Here $\mathcal{H}|_{E_\omega}$ is nondegenerate and contributes $n_-(\mathcal{H}|_{E_\omega})$ negative directions. For Part 2, summing over all real eigenvalues gives $n_i^-(\mathcal{L})$, completing (6.2). For Part 1, by PHS $K\overline{\mathcal{H}}K = \mathcal{H}$, each positive real eigenvalue $\omega > 0$ with negative energy $\langle \Phi, \mathcal{H}\Phi\rangle < 0$ (equivalently negative Krein signature $\langle \Phi, J\Phi\rangle < 0$) pairs with $-\omega < 0$ having the identical negative energy, contributing **$2$** to $n_-(\mathcal{H})$ (total $2 k_i^-$). Positive-Krein modes at $\omega > 0$ (and their negative-Krein partners at $-\omega < 0$) have $\langle \Phi, \mathcal{H}\Phi\rangle > 0$ and contribute $0$.

Summing all block inertias on $\mathcal{K} = \mathbb{C}^{2N}$ gives $n_-(\mathcal{H}) = n_0^- + k_r + 2 k_c + 2 k_i^-$, proving (6.1) (and likewise (6.2) on each finite-dimensional fixed-$k_\parallel$ strip block). $\square$

**Remark 6.1 (Obstruction to Infinite Half-Space Extension of Theorem 3 and Corollary 6.1).** *Theorem 3 and Corollary 6.1 are strictly finite-lattice and finite-width periodic-strip results and are NOT claimed on the infinite half-space $\mathbb{N}_0 \times \mathbb{Z}^{d-1}$ hosting an extended bulk stationary state ($\liminf_{|x|\to\infty}|\psi_{*,B}(x)| > 0$). On such an infinite half-space: (i) total power $N[\psi_{*,E}] = \infty$ and the Vakhitov–Kolokolov derivative $dN/d\mu$ are undefined; (ii) as noted in the proof of Theorem 1, the extended Goldstone vector $\Phi_0 = (i\psi_{*,E}, -i\bar\psi_{*,E})^T$ does not lie in $\ell^2(\Lambda_E)$; and (iii) $0$ can lie inside the essential spectrum $\sigma_{\mathrm{ess}}(\mathcal{H}_{\mathrm{BdG},E})$ (e.g., an acoustic phase branch touching $\omega = 0$ at $k = 0$), so $\mathcal{H}_{\mathrm{BdG},E}$ has no spectral gap above $0$ on $\Phi_0^\perp$ as required for finite-volume orbital coercivity. On the infinite half-space, spectral stability $\sigma(\mathcal{L}_{\mathrm{BdG},E}) \subset \mathbb{R}$ in the Krein-definite regime ($\mathcal{H}_{\mathrm{BdG},B}, \mathcal{H}_{\mathrm{BdG},E} \succeq 0$) is instead proved directly by Lemma 5.1 and Theorem 2 Part 1 without invoking $N$, $dN/d\mu$, or $\Phi_0 \in \ell^2$, whereas infinite-volume Hamilton–Krein counting and nonlinear orbital stability around extended backgrounds with $0 \in \sigma_{\mathrm{ess}}(\mathcal{H})$ remain open.*

**Corollary 6.1 (Finite-Lattice and Periodic-Strip Stability Conditions and Nonlinear Orbital Stability).** *Under the finite-lattice or finite-width periodic-strip hypotheses of Theorem 3:*
1. *(Sufficient condition for spectral + finite-sample nonlinear orbital stability)* *If $n_-(\mathcal{H}_{\mathrm{BdG},E}) = n_0^-$ (in particular, if $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$ with $dN/d\mu > 0$), then $k_r = k_c = k_i^- = 0$: all bulk and topologically predicted edge modes on the finite lattice or strip are spectrally stable ($\mathrm{Im}\,\omega = 0$) with positive Krein signature. Moreover, on any finite lattice (where $\mathcal{H}_{\mathrm{BdG},E}$ necessarily has a spectral gap above $0$ on the orthogonal complement of $\Phi_0$ in $\mathbb{C}^{2N}$, or on the constant-norm tangent hyperplane $T_{\psi_{*,E}}\mathcal{S}_N$ when $n_- = 1 = n_0^-$ via Grillakis–Shatah–Strauss 1987; similarly at any fixed commensurate strip period $L_2 < \infty$), $\mathcal{G}_\mu$ is locally strictly convex modulo $U(1)$ on the conserved-norm manifold $N[\psi] = N[\psi_{*,E}]$, implying **nonlinear orbital Lyapunov stability** on that finite system: for every $\varepsilon > 0$ there exists $\delta > 0$ such that $\|\psi(0) - \psi_{*,E}\|_2 < \delta \implies \sup_{t \in \mathbb{R}} \inf_{\theta\in\mathbb{R}} \|\psi(t) - e^{i\theta}\psi_{*,E}\|_2 < \varepsilon$.*
2. *(Parity obstruction to stability)* *Whenever $n_{\mathrm{eff}}^- := n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-$ is **odd**, $k_r \ge 1$ is strictly forced: the boundary is guaranteed to host at least one exponentially growing purely imaginary mode $\omega = i\gamma$ ($\gamma > 0$).*
3. *(Even indefinite boundary regime)* *When $n_{\mathrm{eff}}^- = 2m > 0$ is even (with $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$), the finite lattice or strip remains spectrally stable **if and only if** $k_i^- = m$ (all $m$ negative-energy pairs sit at real frequencies with negative Krein signature, avoiding collisions with positive-Krein bulk bands and topological edge modes).*

### 6.2. Partial Predictive Characterization and Minimal Additional Boundary/Stability Data

Combining Theorems 1, 2, 2', and 3 yields the following partial characterization of PC-005257:

**Theorem 4 (Partial Predictive Bulk–Edge and Stability Criterion — Minimal Data Classification).** *Consider a conservative photonic lattice in $\mathfrak{L}_{\mathrm{phot}}$ with a bounded (possibly spatially non-uniform) bulk stationary state $\psi_{*,B}$ at frequency $\mu$ and a target bulk BdG spectral gap $I_{\mathrm{gap}} = (\omega_-,\omega_+) \subset (0,\infty)$.*

- **Regime A (Krein-Definite / Thermodynamically Stable Regime — Sufficient Conditions):** *Bulk BdG topology predicts robust, dynamically stable ($\sigma(\mathcal{L}_{\mathrm{BdG},E}) \subset \mathbb{R}$) edge excitations whenever:*
  1. *(Boundary existence)* *The half-space stationary equation admits a bulk-asymptotic boundary-relaxed solution $\psi_{*,E}$ (guaranteed by Theorem 1 whenever the boundary-cut homotopy amplitude Hessian remains boundedly invertible).*
  2. *(Krein definiteness)* $\mathcal{H}_{\mathrm{BdG},B}(\psi_{*,B}) \succeq 0$ *and* $\mathcal{H}_{\mathrm{BdG},E}(\psi_{*,E}) \succeq 0$ *(so no negative Hessian eigenvalues occur).*
  3. *(Bulk BdG gap & real-space invariant)* *The positive-frequency bulk gap $I_{\mathrm{gap}} \subset (0,\infty)$ is open for $\mathcal{L}_{\mathrm{BdG},B}(\psi_{*,B})$ and has nonzero real-space Krein–Chern / Krein–Bott invariant $C_{\mathrm{Krein}}(I_{\mathrm{gap}}) \neq 0$ (in 2D) or nontrivial inversion-protected Krein–Zak / Krein–Resta invariant $P_{\mathrm{Krein}} = \frac{1}{2}$ with boundary-preserving symmetry (in 1D).*
  *Under (1)–(3), edge modes with $\mathrm{Im}\,\omega = 0$ and positive Krein signature are strictly guaranteed, quantitatively immune to arbitrary bulk spatial intensity variation and arbitrary $1$-confined boundary intensity relaxation.*

- **Regime B (Indefinite Regime — Additional Non-Bulk Data That Must Be Computed):** *Whenever $\mathcal{H}_{\mathrm{BdG},E}$ or $\mathcal{H}_{\mathrm{BdG},B}$ is not positive semidefinite (or when boundary continuation is non-unique), bulk data alone are provably insufficient (as demonstrated by the defect-free coexisting-branch counterexample in §7.1). Theorem 4 does not derive boundary stability in Regime B from bulk data alone; instead, the additional non-bulk data that must be computed directly on the boundary-terminated system (or finite lattice / periodic strip) are:*
  1. **Branch selection data**: Direct verification of existence and selection of the specific bulk-asymptotic boundary-relaxed stationary branch $\psi_{*,E}$ (ruling out saddle-node fold disappearance and distinguishing coexisting boundary branches).
  2. **Bulk spectral stability & gap Krein-definiteness**: $\sigma(\mathcal{L}_{\mathrm{BdG},B}) \subset \mathbb{R}$ (no bulk modulational instability) AND uniform Krein signature across the bulk bands bounding $I_{\mathrm{gap}}$ (ruling out opposite-Krein bulk overlap across $I_{\mathrm{gap}}$, as in Peano & Schulz-Baldes 2018 §5).
  3. **Finite-system boundary Morse index & Krein-resonance data**: On finite lattices and periodic strips, direct computation of the finite excess negative index $n_{\mathrm{eff}}^- = n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-$ (requiring $n_{\mathrm{eff}}^-$ to be even, or $0$ for guaranteed stability) AND direct spectral check that none of the $n_{\mathrm{eff}}^- / 2$ negative-Krein boundary modes collide with the positive-Krein bulk continuum or the topologically forced in-gap edge modes ($k_r = k_c = 0 \iff 2 k_i^- = n_{\mathrm{eff}}^-$); on an infinite half-space with extended background and $0 \in \sigma_{\mathrm{ess}}(\mathcal{H})$, direct analysis of the essential and discrete Krein spectrum is required.

---

## 7. Concrete Nonlinearity-Induced Models and Quantitative Verification Summary

All analytical formulas and theorems above are independently tested in the standalone script [`verify_all.py`](verify_all.py) (executed with `python3 -I -W error`, zero warnings, exit code 0 in `16.97 s`; full unedited output in [`verification_output.txt`](verification_output.txt)).

### 7.1. Model 1: 1D Convex Kerr-Coupler Photonic SSH Lattice (Tests 1–3)

We consider the strictly Hamiltonian, convex, inversion-symmetric 1D photonic SSH lattice with on-site Kerr $g > 0$ and intracell Kerr-coupler supermode energy $\frac{\gamma}{2}|\psi_{x,A} + \psi_{x,B}|^4$:
$$
\mathcal{E}_{1\mathrm{D}}[\psi,\bar\psi] = \sum_x \Big[-t_1(\bar\psi_{x,A}\psi_{x,B} + \mathrm{c.c.}) - t_2(\bar\psi_{x,B}\psi_{x+1,A} + \mathrm{c.c.}) + \frac{g}{2}\big(|\psi_{x,A}|^4 + |\psi_{x,B}|^4\big) + \frac{\gamma}{2}|\psi_{x,A} + \psi_{x,B}|^4\Big],
\tag{7.1}
$$
with $t_1 = 1.4 > t_2 = 0.6 > 0$, $g = 0.4$, $\gamma = 0.5$. In the linear limit ($I_0 = 0$), $|t_1| > |t_2|$ so the lattice is **topologically trivial** ($\gamma_{\mathrm{Zak}} = 0$). On the uniform ground stationary state $\psi_{*,B}(x) = \sqrt{I_0/2}(1,1)^T$ with $\mu = -(t_1+t_2) + \frac{1}{2}g I_0 + 4\gamma I_0$, the frozen intracell coupling is $t_{1,\mathrm{NL}} = -t_1 + 2\gamma I_0$, whereas the BdG diagonal block has $t_{1,A} = -t_1 + 4\gamma I_0$ plus pairing $B_{\mathrm{intra}} = \frac{1}{2}gI_0 I_2 + 2\gamma I_0 \mathbf{1}_{2\times 2}$.

- **Bulk phase diagram & linearization mismatch (Test 1)**:

| $I_0$ | $\min\sigma(\mathcal{H}_{\mathrm{BdG},B})$ | $\max_{k\neq 0}|\mathrm{Im}\,\omega|$ | BdG gap | $t_{1,\mathrm{NL}}$ ($\gamma_{\mathrm{NL}}/\pi$) | $\gamma_{\mathrm{Krein-Zak}}/\pi$ | $\xi_2(0)\xi_2(\pi)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `+0.00e+00` | `1.11e-16` | `[1.2000, 2.8000]` (`1.6000`) | `-1.40` (`0`) | `+0.0000` | `+1.0000` |
| `0.20` | `-1.05e-15` | `6.93e-16` | `[1.5799, 2.4397]` (`0.8598`) | `-1.20` (`0`) | `+0.0000` | `+1.0000` |
| `0.50` | `-4.94e-16` | `1.06e-15` | `[1.8974, 2.0199]` (`0.1225`) | `-0.90` (`0`, **mismatch**) | `+1.0000` | `-1.0000` |
| `0.70` | `-2.89e-16` | `1.69e-15` | `[1.5336, 2.2663]` (`0.7327`) | `-0.70` (`0`, **mismatch**) | `+1.0000` | `-1.0000` |
| `0.90` | `+6.25e-16` | `2.78e-15` | `[1.1662, 2.3683]` (`1.2021`) | `-0.50` (`1`) | `+1.0000` | `-1.0000` |

  On an inversion-symmetric period-4 spatially modulated 1D bulk ring ($L = 24$, $\delta_V = 0.25$, cell intensity varying over $I_{\mathrm{cell}} \in [0.6019, 0.8006]$, Newton residual `4.4e-16`), the real-space Krein–Resta polarization (5.11) jumps from `0.00000000` ($I_0 = 0$) to `0.50000000` ($I_0 = 0.7$).

- **Open-chain boundary relaxation & full nonlinear RK4 verification (Test 2)**: At $I_0 = 0.70$ ($L = 30$), Newton converges to residual `4.996e-16`; the edge cell intensity relaxes by **15.91%** ($I(0) = 0.588647$ vs. $I_B = 0.700000$), converging exponentially into the bulk at rate $\kappa = 2.9814$ ($|\psi_{*,E}(14) - \psi_{*,B}| = 0.000$). The open-chain Hessian satisfies $\mathcal{H}_{\mathrm{BdG},E} \succeq 0$ (`min_eig = +1.279e-15`, `second_min = +1.808e-03`), with `max|Im(w!=0)| = 0.000` and two degenerate positive-Krein topological edge modes at $\omega_{\mathrm{edge}} = 1.698330$ (`left_3cell_weight = 0.9740`, Krein $= +0.9349$). At the mismatch intensity $I_0 = 0.50$ (where $\gamma_{\mathrm{NL}} = 0$), two dynamically stable in-gap edge modes indeed appear at $\omega \in \{1.91674, 1.93069\}$. Under full nonlinear RK4 evolution ($T = 50.0$, $\Delta t = 0.005$, $\epsilon = 0.01$), relative energy and norm drift remain `1.20e-13` and `3.20e-13`, the left 4-cell excitation fraction stays $\ge 0.9911$ throughout, and the FFT peak $\omega_{\mathrm{FFT}} = 1.69629$ matches $\omega_{\mathrm{edge}} = 1.69833$.

- **Failure counterexamples, Hamilton–Krein index regimes, & saddle-node fold (Test 3, $L=24, I_0=0.70$)**:

| Configuration | $u_0 = \psi_{0,A}$ | $dN/d\mu$ ($n_0^-$) | $n_-(\mathcal{H})$ | $(k_r, k_c, k_i^-)$ | $k_r+2k_c+2k_i^-$ | Key mode / RK4 growth rate |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| Branch 1, $V_{\mathrm{edge}} = 0.0$ (defect-free) | `+0.4553` | `+10.95` (`0`) | `0` | `(0, 0, 0)` | `0` | Dynamically stable |
| Branch 1, $V_{\mathrm{edge}} = -3.0$ | `+1.6302` | `+11.96` (`0`) | `1` | `(1, 0, 0)` | `1` | $\omega = 0.188576 i$; $\gamma_{\mathrm{NL}} = 0.188619$ (`rel_err = 2.25e-4`) |
| Branch 2, $V_{\mathrm{edge}} = -2.5$ | `-0.1450` | `+10.69` (`0`) | `2` | `(0, 0, 1)` | `2` | Indefinite yet stable: real neg-Krein $\omega = 2.6506$ |
| **Branch 2, $V_{\mathrm{edge}} = 0.0$ (defect-free!)** | `-0.2259` | `+10.47` (`0`) | `2` | `(0, 1, 0)` | `2` | $\omega = 0.7444 + 0.042695 i$; $\gamma_{\mathrm{NL}} = 0.042681$ (`rel_err = 3.17e-4`) |

  Both defect-free ($V_{\mathrm{edge}} = 0$) branches converge to the identical bulk state ($|\psi_{*,E}^{(2)}(12) - \psi_{*,B}| = 8.67\times 10^{-16}$), proving irreducibility of boundary-branch and Morse-index data. Varying boundary-site Kerr $g_{\mathrm{edge}}$ triggers a clean boundary saddle-node fold at $g_{\mathrm{edge}}^* = -1.582446$ ($u_0^* = 0.7400$), where $\lambda_{\min}(L_+)$ crosses zero (`+0.0856 -> -0.0217 -> -0.1241`), and past the fold ($g_{\mathrm{edge}} = -1.70$) the bulk-asymptotic branch ceases to exist.

### 7.2. Model 2: 2D Purely On-Site Kerr–QWZ Photonic Chern Lattice (Tests 4–8)

We consider the strictly Hamiltonian 2D QWZ photonic lattice with purely on-site repulsive Kerr nonlinearity ($m_0 = 2.5 > 2$, trivial linear limit $C_{\mathrm{lin}} = 0$, $g_1 = g_2 = 1.0$):
$$
\mathcal{E}_{2\mathrm{D}}[\psi,\bar\psi] = \langle \psi, H_0^{\mathrm{QWZ}}\psi\rangle + \sum_{x,y}\left(\frac{g_1}{2}|\psi_{x,y,1}|^4 + \frac{g_2}{2}|\psi_{x,y,2}|^4\right).
\tag{7.2}
$$

- **Bulk triple separation $C(H_{\mathrm{NL}}) \neq C(A) \neq C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}})$ (Test 4)**:

| $I_0$ | $\min\sigma(\mathcal{H}_{\mathrm{BdG},B})$ | $\max_{\mathbf{k}\neq 0}|\mathrm{Im}\,\omega|$ | BdG gap | $C(H_{\mathrm{NL}})$ | $C(A)$ | $C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `+0.00e+00` | `4.66e-16` | `[4.0000, 5.0000]` (`1.0000`) | `0` | `0` | `0` |
| `0.80` | `+4.44e-16` | `1.85e-15` | `[4.2000, 4.7329]` (`0.5329`) | `0` | `-1` | `-1` (**$H_{\mathrm{NL}}$ mismatch**) |
| `1.50` | `+0.00e+00` | `1.81e-15` | `[3.5000, 5.2915]` (`1.7915`) | `-1` | `-1` | `-1` |
| `2.75` | `+0.00e+00` | `2.09e-15` | `[3.8730, 4.2500]` (`0.3770`) | `-1` | `+1` | `-1` (**pairing $B$ flips Chern!**) |
| `3.50` | `+0.00e+00` | `2.33e-15` | `[3.5000, 4.2426]` (`0.7426`) | `-1` | `+1` | `+1` (**opposite chirality to $H_{\mathrm{NL}}$!**) |

- **Spatially non-uniform + disordered 2D bulk & real-space Krein–Bott index (Test 5)**: On a $10 \times 10$ periodic torus with superlattice modulation plus random disorder $V(x,y) = 0.35(-1)^x + 0.15\cos(2\pi y/L_y) + \eta_{xy}$ ($\eta_{xy} \in [-0.15, 0.15]$) on sublattice 2, the self-consistent bulk state at $I_0 = 1.5$ (residual `2.66e-15`) exhibits 75.2% spatial intensity variation ($I_{\mathrm{cell}} \in [1.1152, 1.9540]$) with $\mathcal{H}_{\mathrm{BdG},B} \succeq 0$ (`min_eig = +1.78e-15`), open positive gap `[3.5001, 5.2341]`, and exact real-space Krein–Bott index $\mathrm{Bott}_{\mathrm{Krein}} = \mathbf{-1.0000000000}$ (versus `0.0000000000` at $I_0 = 0$). Cutting an open $x$-boundary on this exact same disordered lattice (residual `1.33e-15`, `min_eig = +3.55e-15`) yields 4 dynamically stable in-gap modes in `[3.70, 5.05]`, all with $> 98.34\%$ weight in the two outermost edge columns.

- **Open ribbon boundary relaxation, spectral flow, and 2D nonlinear RK4 chiral propagation (Tests 6–7)**: At $I_0 = 1.5$ ($L_x = 26$), Newton converges to `6.661e-16` with **27.42%** boundary intensity relaxation ($I(0) = 1.088702$ vs. $I_B = 1.500000$, $|\psi_1(0)| = 0.092634$), exponential bulk decay $\kappa = 2.9477$ ($|\psi_{*,E}(12) - \psi_{*,B}| = 3.73\times 10^{-17}$), positive-semidefinite ribbon Hessian (`min_eig = -2.13e-16`, `max|Im(ky!=0)| = 8.72e-15`), exact left-edge chiral spectral flow $\mathcal{N}_{\mathrm{left}}(\omega=4.30) = -1 = C_{\mathrm{Krein}}$, and chiral group velocity $v_g(\pi) = -0.976699$. At the mismatch intensity $I_0 = 0.80$ (where $C(H_{\mathrm{NL}}) = 0$), the relaxed ribbon hosts a dynamically stable left-edge chiral mode at $\omega = 4.6477$ (`98.1%` left-localized). On a $16 \times 32$ cylinder under full 2D nonlinear RK4 propagation ($T = 10.0, \Delta t = 0.004$), a Gaussian left-edge Bogoliubov wavepacket propagates unidirectionally from $y(0) = 16.000$ to $y(T) = 6.425$ with $v_{\mathrm{NL}} = -0.95682$ (within `2.03%` of $v_g^{\mathrm{BdG}} = -0.97670$), minimum 3-column edge confinement `0.9984`, and conservation errors `dE_rel = 5.37e-11`, `dN_rel = 6.68e-11`.

- **2D boundary-induced Krein instability counterexample (Test 8)**: Keeping the exact same positive-semidefinite bulk ($m_0 = 2.5, I_0 = 1.5, \mathcal{H}_{\mathrm{BdG},B} \succeq 0, C_{\mathrm{Krein}} = -1$), adding a localized boundary detuning $V_{1,\mathrm{edge}} = -5.0$ at $x = 0$ produces a bulk-asymptotic relaxed state (`res = 4.44e-16`, $|\psi_{*,E}(8) - \psi_{*,B}| = 2.14\times 10^{-10}$) satisfying the fixed-$k_y$ Krein–Pontryagin identity (6.2) $n_-(\mathcal{H}(k_y)) = n_+(\mathcal{L}(k_y)) + n_i^-(\mathcal{L}(k_y))$ across all 31 nonzero cylinder momenta, with a 100.0%-left-edge-localized dynamically unstable mode $\omega = +0.06031 + 0.04280 i$ at $k_y = 22\cdot 2\pi/32$ (and a high-frequency boundary Krein resonance $\omega = -5.23543 + 0.06024 i$, 98.6% left-localized, at $V_{1,\mathrm{edge}} = -10.0$). Full 2D nonlinear RK4 simulation ($16 \times 32$, $T = 40.0$) confirms exponential instability growth $\gamma_{\mathrm{NL}} = 0.042431$ matching $\gamma_{\mathrm{BdG}} = 0.042800$ (`rel_err = 8.62e-3`, `dE_rel = 6.55e-10`).

---

## 8. Verified References

See [`sources.md`](sources.md) for the complete list of directly opened and verified primary and supporting references: Mehrabad, Mittal, & Hafezi (2023, `arXiv:2305.16528`), Sone, Ezawa, Ashida, Yoshioka, & Sagawa (2024, *Nature Physics* **20**, 1164–1170, `arXiv:2307.16827`), Peano & Schulz-Baldes (2018, *J. Math. Phys.* **59**, 031901, `arXiv:1708.08798`), Peano, Houde, Marquardt, & Clerk (2016, *Phys. Rev. X* **6**, 041026, `arXiv:1604.04179`), Shindou et al. (2013, *Phys. Rev. B* **87**, 174427, `arXiv:1204.3349`), Bardyn, Karzig, Refael, & Liew (2016, *Phys. Rev. B* **93**, 020502, `arXiv:1503.08824`), Hadad, Khanikaev, & Alù (2016, *Phys. Rev. B* **93**, 155112, `arXiv:1512.05763`), Tuloup, Bomantara, Lee, & Gong (2020, *Phys. Rev. B* **102**, 115411, `arXiv:2006.09753`), Jezequel & Delplace (2022, *Phys. Rev. B* **105**, 035410, `arXiv:2107.10016`), Isobe, Yoshida, & Hatsugai (2024, *Phys. Rev. Lett.* **132**, 126601, `arXiv:2310.12577`), Schulz-Baldes, Kellendonk, & Richter (2000, *J. Phys. A* **33**, L27, `arXiv:cond-mat/9912186`), Kapitula & Stefanov (2012, `arXiv:1210.6005`), Kapitula, Kevrekidis, & Sandstede (2004, *Physica D* **195**, 263–282), and Grillakis, Shatah, & Strauss (1987, *J. Funct. Anal.* **74**, 160–197).
