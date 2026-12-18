# Partial Constructive Result for PC-012505: Soliton Combs Enabled by a Pump-Induced Topological Transition

**Verdict (Conditional Partial Result): YES in an idealized fixed coupled-ring QWZ architecture with orthogonal TE/TM XPM.** Holding the fabricated photonic lattice and all imposed coupling modulations strictly fixed, increasing the power $P$ of a single monochromatic continuous-wave (CW) optical drive can induce a genuine, dynamically stable bulk topological phase transition (Chern number $C(P): 0 \to +1$ and real-space Bott index $B(P): 0 \to +1$) solely through standard isotropic third-order ($\chi^{(3)}$) Kerr nonlinearity. Above the critical drive power $P_c$, the induced Chern phase supplies a unidirectional chiral boundary channel inside the reopened bulk topological bandgap that spontaneously captures a bright temporal dissipative Kerr soliton (DKS), remains stable against full-lattice broadband perturbations, and emits a broadband, mutually phase-locked optical frequency comb at a spatially separated drop port (while missing-site boundary routing shifts the finite-lattice edge resonance by $+12.35\,\kappa_{\mathrm{eff}}$, requiring laser re-tuning to form a soliton on the finite $5\times 5$ defect array).

---

## 1. Problem Context and Verified Literature Positioning

Physics Commons problem **PC-012505** (*Soliton combs enabled by a pump-induced topological transition*), posed in the 2026 Perspective on topological optical frequency combs by R. Li and W. Zhang (`arXiv:2609.21375`, Section 5), asks:

> *Consider a nonlinear photonic lattice whose weak-drive state has trivial bulk topology. With the fabricated lattice and any imposed coupling modulation held fixed, can increasing the optical drive change the topology of the operating state through its optical nonlinearity? Determine whether the induced phase can supply a boundary channel that sustains a stable temporal soliton and emits mutually phase-locked comb lines. A demonstration should identify the change of topology as a function of drive and connect the comb to the induced channel.*

Existing literature has established the two halves of this program separately, but not their self-consistent synthesis:

1. **Topological optical frequency combs in linearly nontrivial lattices:** S. Mittal, G. Moille, K. Srinivasan, Y. K. Chembo, and M. Hafezi (*Nat. Phys.* **17**, 1169–1176, 2021; `arXiv:2101.02229`) proposed and C. J. Flower et al. (*Science* **384**, 1356–1361, 2024; `arXiv:2401.15547`) experimentally demonstrated Kerr frequency combs in 2D silicon-nitride ($\mathrm{Si_3N_4}$) coupled-ring arrays whose **linear (weak-drive)** band structure is already topologically nontrivial.
2. **Nonlinearity-induced topological transitions without temporal soliton combs:** L. J. Maczewsky et al. (*Science* **370**, 701–704, 2020; `arXiv:2010.12250`) demonstrated a transient nonlinearity-induced Floquet topological insulator in coupled waveguides; T. Dai et al. (*Nat. Phys.* **20**, 101–108, 2024; `10.1038/s41567-023-02244-8`) demonstrated nonlinearity-controlled non-Hermitian topological transitions in silicon nanophotonic rings; and K. Sone, M. Ezawa, Y. Ashida, N. Yoshioka, and T. Sagawa (*Nat. Phys.* **20**, 1164–1170, 2024; `arXiv:2307.16827`) formulated the nonlinear Chern number $C_{\mathrm{NL}}$ and proved nonlinearity-induced topological phase transitions in the conservative 2D nonlinear Qi–Wu–Zhang (QWZ) model.

Combining a pump-induced bulk topological transition with a stable temporal soliton frequency comb on the induced boundary channel faces **two non-trivial dynamical obstructions** that do not arise in either problem alone:

1. **Bulk Modulational-Instability (MI) Obstruction (Proposition 0 below):** A strong uniform CW bulk pump in the *same* longitudinal mode family as the soliton comb cannot invert a bulk Dirac band gap without triggering explosive four-wave-mixing (FWM) bulk MI at the inverted Dirac pocket.
2. **Transverse Supermode (Zakharov–Rubenchik) Soliton Breakup:** Even after a clean topological edge band opens, a temporal bright soliton occupying a single chiral edge supermode $q_0$ is coupled by Kerr FWM to adjacent chiral edge supermodes $(q_0+m, q_0-m)$ whose linear super-ring free spectral range (FSR) $\pm m\Omega_{\mathrm{SR}}$ cancels identically, generically driving transverse snake/neck instability unless the supermode curvature $d_m$ lies in a provably Krein-gapped stability window.

Below, we resolve **both** obstructions analytically and verify the complete coupled 2D multimode PDE dynamics with zero approximations in the companion deterministic verification script `verify_all.py` (archived output in `verification_output.txt`).

---

## 2. Single-Mode-Family Bulk MI Obstruction and Fixed-Lattice Physical Model

### Proposition 0 (Bulk MI Obstruction in a Single-Mode-Family Inverted Chern Lattice)
*Suppose a 2D two-band nonlinear coupled-resonator lattice with nonzero group-velocity dispersion $D_2 \neq 0$, Kerr coefficient $g \neq 0$, and loss $\kappa \ll J$ is driven by a spatially uniform CW pump in the same longitudinal mode family ($\mu = 0$) as the comb, at a frequency $\omega_p$ inside the induced topological bandgap ($E_-(\mathbf{k}) < 0 < E_+(\mathbf{k})$ in the frame rotating at $\omega_p$). To drive a bulk band inversion across a Dirac point of gap scale $\Delta M \sim J \gg \kappa$, the self-Kerr shift on at least one sublattice $p \in \{A, B\}$ must satisfy $|g I_p^*| \sim J \gg \kappa$. After topological band inversion, sublattice $p$ necessarily carries $\mathcal{O}(1)$ eigenvector weight in **both** the upper bulk band ($E_+(\mathbf{k}_+) > 0$ at a non-inverted high-symmetry momentum $\mathbf{k}_+$) and the lower bulk band ($E_-(\mathbf{k}_-) < 0$ at the inverted Dirac momentum $\mathbf{k}_-$). Consequently, for either sign of dispersion ($D_2 > 0$ or $D_2 < 0$), the parametric FWM phase-matching condition $E_\pm(\mathbf{k}_\pm) + \frac{1}{2} D_2 \mu^2 = 0$ is satisfied at a finite longitudinal mode $\mu_* \approx \sqrt{2 |E_\pm(\mathbf{k}_\pm)| / |D_2|}$, where the anomalous pairing gain $|g I_p^*| \cdot |u_{p,\pm}(\mathbf{k}_\pm)|^2 \sim J \gg \kappa$ overwhelms cavity loss and triggers explosive bulk modulational instability.*

### Fixed Physical Photonic Lattice Bypassing the Obstruction
Every integrated thick silicon-nitride ($\mathrm{Si_3N_4}$) microring resonator naturally supports two linearly orthogonal waveguide polarizations — **TE** (field $a_{\mathbf{r}, s}(\tau, t)$) and **TM** (field $b_{\mathbf{r}, s}(\tau, t)$) — which interact solely via standard isotropic cubic $\chi^{(3)}$ self-phase modulation (SPM) and cross-phase modulation (XPM) with exact textbook ratio $\eta = \frac{1}{3}$ ($2\eta = \frac{2}{3}$, with zero phase-matched TE–TM parametric pairing $b^2 a^*$ due to waveguide birefringence). In standard dispersion-engineered rectangular $\mathrm{Si_3N_4}$ waveguides, the fundamental TE mode exhibits **anomalous** dispersion ($D_{2,a} > 0$, supporting bright temporal dissipative Kerr solitons), whereas the orthogonal TM mode exhibits **normal** dispersion ($D_{2,b} < 0$).

We consider a fixed $N_x \times N_y$ 2D square lattice of coupled microring unit cells $\mathbf{r} = (x, y) \in \{0, \dots, N_x-1\} \times \{0, \dots, N_y-1\}$, each containing two site rings $s \in \{A, B\}$ ($2 N_x N_y$ site rings total) with a fixed geometric circumference offset producing a static staggered cold-cavity resonance detuning $+M_0$ on $A$ and $-M_0$ on $B$, coupled by passive detuned link rings implementing the **2D Qi–Wu–Zhang (QWZ) Chern-insulator hopping Hamiltonian** for a single ring circulation pseudospin (e.g., CCW circulation in each ring, identical in architecture to Mittal et al. 2021 and Flower et al. 2024):
$$
\big(H_{\mathrm{QWZ}}\,\mathbf{v}\big)_{\mathbf{r}}
= M_0 \sigma_z \mathbf{v}_{\mathbf{r}}
+ T_x \mathbf{v}_{\mathbf{r}-\hat{\mathbf{x}}} + T_x^\dagger \mathbf{v}_{\mathbf{r}+\hat{\mathbf{x}}}
+ T_y \mathbf{v}_{\mathbf{r}-\hat{\mathbf{y}}} + T_y^\dagger \mathbf{v}_{\mathbf{r}+\hat{\mathbf{y}}},
$$
where $\mathbf{v}_{\mathbf{r}} = (v_{\mathbf{r},A}, v_{\mathbf{r},B})^T$, and the fixed nearest-neighbor link-ring hopping matrices are
$$
T_x = \frac{J}{2}(\sigma_z + i\sigma_x) = \frac{J}{2}\begin{pmatrix} 1 & i \\ i & -1 \end{pmatrix},
\qquad
T_y = \frac{J}{2}(\sigma_z + i\sigma_y) = \frac{J}{2}\begin{pmatrix} 1 & 1 \\ -1 & -1 \end{pmatrix}.
$$
Every matrix entry has identical coupling magnitude $J/2$ and fixed synthetic hopping phase in $\{0, \pi, +\pi/2\}$, realized passively by fixed link-ring path-length shifts. For maximal simplicity and zero fine-tuning, we take **identical** linear lattice Hamiltonians $H_{\mathrm{QWZ}}^{(a)} = H_{\mathrm{QWZ}}^{(b)} = H_{\mathrm{QWZ}}$ (identical hopping $J_b = J = 1$ and identical cold mass $M_{0,b} = M_0 = 2.25\,J > 2J$) and **identical** uniform focusing Kerr nonlinearity $g > 0$ on all site rings.

Under Bloch's theorem $\mathbf{v}_{\mathbf{r}} = e^{i\mathbf{k}\cdot\mathbf{r}} \tilde{\mathbf{v}}(\mathbf{k})$ (verified symbolically in `verify_all.py`, Section 1):
$$
H_{\mathrm{QWZ}}(\mathbf{k})
= M_0 \sigma_z + T_x e^{-ik_x} + T_x^\dagger e^{ik_x} + T_y e^{-ik_y} + T_y^\dagger e^{ik_y}
= J\sin k_x\,\sigma_x + J\sin k_y\,\sigma_y + \big[M_0 + J(\cos k_x + \cos k_y)\big]\sigma_z.
$$
Because $M_0 = 2.25\,J > 2J$, we have $d_z(\mathbf{k}) = M_0 + J(\cos k_x + \cos k_y) \ge 0.25\,J > 0$ everywhere on the Brillouin zone $\mathbb{T}^2$. Thus the weak-drive ($P \to 0$) cold lattice is a **strictly trivial bulk insulator** with bulk Chern number $C(0) = 0$, bulk bandgap $\Delta_{\mathrm{gap}}(0) = 2(M_0 - 2J) = 0.50\,J$, and **zero** boundary states.

### Exact Driven-Dissipative Coupled Multimode Lugiato–Lefever PDE
The conservative optical dynamics are generated by the exact real-valued $\chi^{(3)}$ Hamiltonian functional in the frame rotating at the **single** CW laser frequency $\omega_p$ and single-ring FSR $D_1 = \Omega_R$ (with fast-time azimuthal coordinate $\tau \in [-\pi, \pi)$ conjugate to longitudinal mode index $\mu \in \mathbb{Z}$):
$$
\mathcal{H}[\mathbf{a}, \mathbf{b}]
= \int_{-\pi}^{\pi} \frac{d\tau}{2\pi} \Bigg\{
\sum_{\mathbf{r}} \left[
\delta_a |\mathbf{a}_{\mathbf{r}}|^2 + \frac{D_{2,a}}{2}|\partial_\tau \mathbf{a}_{\mathbf{r}}|^2
+ \delta_b |\mathbf{b}_{\mathbf{r}}|^2 + \frac{D_{2,b}}{2}|\partial_\tau \mathbf{b}_{\mathbf{r}}|^2
\right]
+ \mathbf{a}^\dagger H_{\mathrm{QWZ}} \mathbf{a}
+ \mathbf{b}^\dagger H_{\mathrm{QWZ}} \mathbf{b}
- \frac{g}{2} \sum_{\mathbf{r}, s} \Big( |a_{\mathbf{r}, s}|^4 + |b_{\mathbf{r}, s}|^4 + 4\eta |a_{\mathbf{r}, s}|^2 |b_{\mathbf{r}, s}|^2 \Big)
\Bigg\}.
$$
Including intrinsic cavity losses $(\kappa_{\mathrm{in}}, \kappa_b)$, TE input/drop bus waveguide couplings $(\kappa_{\mathrm{ex}}, \kappa_{\mathrm{drop}})$ at opposite corners $\mathbf{r}_{\mathrm{IO}} = (0,0)$ and $\mathbf{r}_{\mathrm{drop}} = (N_x-1, N_y-1)$ (sublattice $A$), and a **single CW laser** of optical power $P \ge 0$ split by a fixed passive polarizer/splitter into a uniform TM bias drive $F_{\mathbf{r}, s}^{(b)} = \alpha_b \sqrt{P}$ ($\alpha_b = 1$, identical on all $A$ and $B$ rings) and a boundary TE input drive $F_{\mathbf{r}, s}^{(a)} = \delta_{\mathbf{r}, \mathbf{r}_{\mathrm{IO}}}\delta_{s, A}\,\alpha_a \sqrt{P}$, the full driven-dissipative multimode coupled PDEs read:
$$
i\frac{\partial \mathbf{a}_{\mathbf{r}}}{\partial t}
= \left(\delta_a - \frac{D_{2,a}}{2}\partial_\tau^2 - i\mathbf{K}_a(\mathbf{r})\right)\mathbf{a}_{\mathbf{r}}
+ (H_{\mathrm{QWZ}}\,\mathbf{a})_{\mathbf{r}}
- g\,\mathrm{diag}\!\Big(|a_{\mathbf{r},A}|^2 + 2\eta|b_{\mathbf{r},A}|^2,\; |a_{\mathbf{r},B}|^2 + 2\eta|b_{\mathbf{r},B}|^2\Big)\mathbf{a}_{\mathbf{r}}
+ i\mathbf{F}_{\mathbf{r}}^{(a)},
$$
$$
i\frac{\partial \mathbf{b}_{\mathbf{r}}}{\partial t}
= \left(\delta_b - \frac{D_{2,b}}{2}\partial_\tau^2 - i\kappa_b\right)\mathbf{b}_{\mathbf{r}}
+ (H_{\mathrm{QWZ}}\,\mathbf{b})_{\mathbf{r}}
- g\,\mathrm{diag}\!\Big(|b_{\mathbf{r},A}|^2 + 2\eta|a_{\mathbf{r},A}|^2,\; |b_{\mathbf{r},B}|^2 + 2\eta|a_{\mathbf{r},B}|^2\Big)\mathbf{b}_{\mathbf{r}}
+ i\mathbf{F}_{\mathbf{r}}^{(b)}.
$$
Here $\delta_a = \omega_0^{(a)} - \omega_p$ and $\delta_b = \omega_0^{(b)} - \omega_p$ differ by the fixed waveguide TE–TM birefringence $\omega_0^{(a)} - \omega_0^{(b)}$. **Every fabricated parameter ($J, M_0, g, \eta, D_{2,a}, D_{2,b}, \kappa_{\mathrm{in}}, \kappa_{\mathrm{ex}}, \kappa_{\mathrm{drop}}, \kappa_b$), the laser frequency ($\delta_a, \delta_b$), and the passive splitting ratio ($\alpha_a, \alpha_b$) are held strictly fixed; only the single scalar optical drive power $P$ is varied.**

---

## 3. Exact Analytical Theorems

### Theorem 1 (Exact Global Monostability and Unconditional Bulk & Finite-OBC BdG Stability)
*Choose the fixed TM cold detuning such that $\Delta_{A,b} \equiv \delta_b + M_0 + 2J \le 0$ (e.g., $\Delta_{A,b} = 0$, i.e., $\delta_b = -(M_0 + 2J) = -4.25\,J$), with $M_0 \ge 0$, $J \ge 0$, $g > 0$, $\kappa_b > 0$, and normal TM dispersion $D_{2,b} \le 0$. Then:*
1. *(Exact $\mathbf{k} = \mathbf{0}$ decoupling & unique bulk operating state)* At $\mathbf{k} = \mathbf{0}$, $H_{\mathrm{QWZ}}(\mathbf{0}) = (M_0 + 2J)\sigma_z$ is strictly diagonal. Hence, in the periodic bulk under uniform TM drive $F_A^{(b)} = F_B^{(b)} = \sqrt{P}$ and zero bulk TE drive ($a^*_{\mathrm{bulk}} = 0$), the exact uniform CW steady state $(b_A^*(P), b_B^*(P))$ obeys two decoupled cubic equations:
   $$
   \Big[(\Delta_{s,b} - g I_s^b)^2 + \kappa_b^2\Big] I_s^b = P, \qquad s \in \{A, B\},
   $$
   where $\Delta_{A,b} = \delta_b + M_0 + 2J \le 0$ and $\Delta_{B,b} = \delta_b - M_0 - 2J = \Delta_{A,b} - 2(M_0 + 2J) < 0$. Setting $c_s \equiv -\Delta_{s,b} \ge 0$,
   $$
   \frac{dP}{dI_s^b} = 3 g^2 (I_s^b)^2 + 4 g c_s I_s^b + c_s^2 + \kappa_b^2 \ge \kappa_b^2 > 0 \qquad \forall\, I_s^b \ge 0.
   $$
   Thus $I_A^b(P)$ and $I_B^b(P)$ are **globally unique, smooth, strictly increasing functions of $P \in [0, \infty)$** with zero bistability or hysteresis.
2. *(Exact unconditional bulk BdG stability via Krein positivity)* For every drive power $P > 0$, every Bloch wave vector $\mathbf{k} \in \mathbb{T}^2$, and every longitudinal mode $\mu \in \mathbb{Z}$, the linearized $4\times 4$ TM Bogoliubov–de Gennes (BdG) generator around $(b_A^*(P), b_B^*(P))$ is $\mathcal{L}_{\mathrm{BdG}}^{(b)}(\mathbf{k}, \mu) = -\kappa_b \mathbb{I}_4 + i\sigma_3 \mathcal{M}(\mathbf{k}, \mu)$ with Hermitian Bogoliubov energy matrix
   $$
   \mathcal{M}(\mathbf{k}, \mu) = \begin{pmatrix} -A(\mathbf{k}, \mu) & -B \\ -B^* & -A^*(-\mathbf{k}, -\mu) \end{pmatrix},
   $$
   where $A(\mathbf{k}, \mu) = (\delta_b - \frac{|D_{2,b}|}{2}\mu^2)\mathbb{I}_2 + H_{\mathrm{QWZ}}(\mathbf{k}) - 2g\,\mathrm{diag}(I_A^b, I_B^b)$ and $B = -g\,\mathrm{diag}((b_A^*)^2, (b_B^*)^2)$. We have the exact spectral upper bound $\lambda_{\max}(H_{\mathrm{QWZ}}(\mathbf{k})) = M_0 + 2J$ (proof: letting $u = 1 - \cos k_x \in [0,2]$ and $v = 1 - \cos k_y \in [0,2]$,
   $$
   (M_0 + 2J)^2 - E(\mathbf{k})^2 = 2JM_0(u + v) + J^2\big[u(2 - v) + v(2 - u)\big] \ge 0
   $$
   identically!). Therefore $-A(\mathbf{k}, \mu) \succeq (-\Delta_{A,b} + \frac{|D_{2,b}|}{2}\mu^2)\mathbb{I}_2 + 2g\,\mathrm{diag}(I_A^b, I_B^b)$. For every $(u, v)^T \in \mathbb{C}^4 \setminus \{0\}$, applying the AM–GM inequality $2 g I_s^b (|u_s|^2 + |v_s|^2) - 2\operatorname{Re}(u_s^* B_{ss} v_s) \ge g I_s^b (|u_s|^2 + |v_s|^2)$ yields
   $$
   \begin{pmatrix} u \\ v \end{pmatrix}^\dagger \mathcal{M}(\mathbf{k}, \mu) \begin{pmatrix} u \\ v \end{pmatrix}
   \ge \left(-\Delta_{A,b} + \frac{|D_{2,b}|}{2}\mu^2\right)(\|u\|^2 + \|v\|^2) + \sum_{s\in\{A,B\}} g I_s^b (|u_s|^2 + |v_s|^2)
   \ge \big(-\Delta_{A,b} + g I_B^b\big)(\|u\|^2 + \|v\|^2) > 0.
   $$
   Because $\mathcal{M}(\mathbf{k}, \mu) \succ 0$, $\sigma_3 \mathcal{M} = \mathcal{M}^{-1/2}(\mathcal{M}^{1/2}\sigma_3\mathcal{M}^{1/2})\mathcal{M}^{1/2}$ is similar to a Hermitian matrix and thus has strictly real eigenvalues. Hence **every** TM BdG eigenvalue satisfies
   $$
   \operatorname{Re}\lambda^{(b)}(\mathbf{k}, \mu) = -\kappa_b < 0 \qquad \forall\, \mathbf{k} \in \mathbb{T}^2,\; \mu \in \mathbb{Z},\; P \ge 0.
   $$
3. *(Exact extension to any finite open lattice)* Because the finite open-boundary matrix $H_{\mathrm{QWZ,OBC}}$ is a principal submatrix of the infinite-lattice operator, Cauchy's interlacing theorem guarantees $\lambda_{\max}(H_{\mathrm{QWZ,OBC}}) \le M_0 + 2J$. The identical AM–GM lower bound therefore proves $\mathcal{M}_{\mathrm{OBC}}(\mu) \succ 0$ and $\operatorname{Re}\lambda_{\mathrm{OBC}}^{(b)}(\mu) = -\kappa_b < 0$ for every longitudinal mode $\mu \in \mathbb{Z}$ on the finite open lattice as well. Meanwhile, since $a^*_{\mathrm{bulk}} = 0$, the bulk TE BdG generator has zero anomalous pairing and decays strictly at $\operatorname{Re}\lambda^{(a)}(\mathbf{k}, \mu) = -\kappa_{\mathrm{in}} < 0$. $\square$

---

### Theorem 2 (Pump-Induced Bulk Topological Transition and High-Drive Self-Saturation)
*On the bulk operating state $(a^* = 0, b^*(P))$, the linearized TE optical Hamiltonian (and simultaneously the particle sector of the TE BdG operator and the fixed-drive nonlinear Bloch Hamiltonian in the sense of Sone et al. 2024) is*
$$
H_{\mathrm{eff}}^{(a)}(\mathbf{k}; P)
= \bar{\delta}_{\mathrm{eff}}(P)\,\mathbb{I}_2
+ J\sin k_x\,\sigma_x + J\sin k_y\,\sigma_y
+ \Big[M_{\mathrm{eff}}(P) + J(\cos k_x + \cos k_y)\Big]\sigma_z,
$$
*with mean frequency shift $\bar{\delta}_{\mathrm{eff}}(P) = \delta_a - \eta g\big(I_A^b(P) + I_B^b(P)\big)$ and drive-controlled topological Dirac mass*
$$
M_{\mathrm{eff}}(P) = M_0 - \eta g\Big(I_A^b(P) - I_B^b(P)\Big).
$$
*Under the conditions of Theorem 1 with $\Delta_{A,b} = 0$ and $\Delta_{B,b} = -2(M_0 + 2J)$:*
1. *(Asymptotic high-drive saturation)* Expanding the unique real root of $g^2 I^3 + 2 c g I^2 + (c^2 + \kappa_b^2) I = P$ as $P \to \infty$ gives $g I(P) = P^{1/3} - \frac{2}{3} c + \mathcal{O}(P^{-1/3})$ (verified symbolically in `verify_all.py`). Subtracting sublattice $B$ ($c_B = 2(M_0 + 2J)$) from sublattice $A$ ($c_A = 0$) yields the exact high-drive saturation limit:
   $$
   \lim_{P \to \infty} g\big(I_A^b(P) - I_B^b(P)\big) = \frac{4}{3}(M_0 + 2J),
   \qquad
   \lim_{P \to \infty} M_{\mathrm{eff}}(P) = M_0 - \frac{4\eta}{3}(M_0 + 2J).
   $$
2. *(Sharp topological phase transition with no re-entrant exit)* For $M_0 = 2.25\,J$ and exact isotropic $\chi^{(3)}$ XPM $\eta = \frac{1}{3}$, we obtain $\lim_{P\to\infty} M_{\mathrm{eff}}(P) = 2.25\,J - \frac{4}{9}(4.25\,J) = \frac{13}{36} J \approx 0.3611\,J \in (0, 2J)$. Since $I_A^b(P) - I_B^b(P)$ increases strictly monotonically from $0$ to $\frac{17}{3} J/g$, $M_{\mathrm{eff}}(P)$ decreases strictly monotonically from $2.25\,J$ across the **unique bulk Dirac gap-closing point** $M_{\mathrm{eff}}(P_c) = 2J$ at $\mathbf{k} = (\pi, \pi)$ (at $P_c = 0.4630152507$) and remains inside the topologically nontrivial Chern window $M_{\mathrm{eff}}(P) \in (0, 2J)$ for all $P > P_c$:
   $$
   C(P) = C_{\mathrm{BdG}}(P) = C_{\mathrm{NL}}(P) = B(P) =
   \begin{cases}
   0, & 0 \le P < P_c \quad (\text{trivial bulk, zero edge channels}), \\
   +1, & P > P_c \quad (\text{pump-induced Chern phase, } 1 \text{ chiral edge channel}).
   \end{cases}
   $$
3. *(Exact zero-penetration chiral edge channel)* At $M_{\mathrm{eff}}(P) = J$ (approached closely at our operating point $P_{\mathrm{op}} = 125.0$, where $M_{\mathrm{eff}} = 1.0178\,J$ and bulk bandgap $\Delta_{\mathrm{gap}} = 1.9644\,J$), the QWZ hopping matrix $T_x = \frac{J}{2}(\sigma_z + i\sigma_x)$ annihilates $\psi_{\mathrm{edge}} = \frac{1}{\sqrt{2}}(1, i)^T$ identically, producing an exact 1-cell-localized CCW chiral edge branch $E_{\mathrm{edge}}(k_y) = \bar{\delta}_{\mathrm{eff}} + J\sin k_y$ traversing the entire bulk bandgap. $\square$

---

### Theorem 3 (Projected Chiral-Edge LLE and Exact Adiabatic TE$\to$TM Kerr Renormalization)
*For $P = P_{\mathrm{op}} > P_c$, let $u_{q_0}(\mathbf{r}, s)$ be a normalized chiral edge eigenmode ($\|u_{q_0}\|_2 = 1$, eigenvalue $E_{q_0}$) of the finite-lattice effective TE Hamiltonian $H_{\mathrm{eff,OBC}}^{(a)} = H_{\mathrm{QWZ,OBC}} - \mathrm{diag}(2\eta g |b_{\mathbf{r},s}^*|^2)$ lying deep inside the induced bulk gap $\Delta_{\mathrm{gap}} \approx 2J$, and separated from adjacent chiral supermodes by the super-ring FSR $\Omega_{\mathrm{SR}} \approx 2\pi J / L_p \gg \kappa_{\mathrm{eff}}$. Expanding $\mathbf{a}(\tau, t) = \psi(\tau, t)\,u_{q_0} + \delta\mathbf{a}_\perp(\tau, t)$ and adiabatically eliminating both the gapped orthogonal TE modes ($\|\delta\mathbf{a}_\perp\| = \mathcal{O}(\delta_{\mathrm{sol}}/\Omega_{\mathrm{SR}}, \delta_{\mathrm{sol}}/\Delta_{\mathrm{gap}})$) and the fast-relaxing TM back-action ($\kappa_b \gg \kappa_{\mathrm{eff}}$) yields the effective 1D chiral-edge Lugiato–Lefever equation:*
$$
\frac{\partial \psi}{\partial t}
= -(\kappa_{\mathrm{eff}} + i\delta_{\mathrm{sol}})\psi
+ i\frac{D_{2,a}}{2}\frac{\partial^2 \psi}{\partial \tau^2}
+ i g_{\mathrm{eff}}^{\mathrm{renorm}} |\psi|^2 \psi
+ F_{\mathrm{eff}},
$$
*with:*
- $\kappa_{\mathrm{eff}} = \kappa_{\mathrm{in}} + \kappa_{\mathrm{ex}} |u_{q_0}(\mathbf{r}_{\mathrm{IO}})|^2 + \kappa_{\mathrm{drop}} |u_{q_0}(\mathbf{r}_{\mathrm{drop}})|^2$,
- $\delta_{\mathrm{sol}} = \delta_a + E_{q_0} > 0$ (red detuning below the induced chiral edge resonance),
- $F_{\mathrm{eff}} = u_{q_0}^*(\mathbf{r}_{\mathrm{IO}})\,F_{\mathrm{IO}}$,
- *and **back-action-renormalized** effective Kerr coefficient:*
  $$
  g_{\mathrm{eff}}^{\mathrm{renorm}}
  = g \sum_{\mathbf{r}, s} |u_{q_0}(\mathbf{r}, s)|^4
  + 2\eta g \sum_{\mathbf{r}, s; \mathbf{r}', s'} |u_{q_0}(\mathbf{r}, s)|^2\,\chi_{\mathbf{r}s,\mathbf{r}'s'}\,|u_{q_0}(\mathbf{r}', s')|^2,
  \qquad
  \chi_{ij} \equiv \left.\frac{\partial |b_i^*|^2}{\partial |a_j|^2}\right|_{\mathbf{a}=0}.
  $$
*Analytically, differentiating $[(g I_A^b + 2\eta g I_a)^2 + \kappa_b^2] I_A^b = P$ at $\Delta_{A,b} = 0$ gives $\frac{\partial I_A^b}{\partial I_a} \to -\frac{4\eta}{3}$ in the high-drive limit $g I_A^b \gg \kappa_b$, which renormalizes the local self-Kerr coefficient on sublattice $A$ by the exact factor*
$$
\frac{g_A^{\mathrm{renorm}}}{g} = 1 - \frac{8\eta^2}{3} = \frac{19}{27} \approx 0.703704 \qquad \left(\eta = \frac{1}{3}\right),
$$
*while leaving sublattice $B$ weakly renormalized ($|\Delta_{B,b}| \gg g I_B^b$). Crucially, $g_{\mathrm{eff}}^{\mathrm{renorm}} > 0$ remains strictly focusing (numerically $g_{\mathrm{eff}}^{\mathrm{renorm}} / g_{\mathrm{eff}}^{\mathrm{bare}} = 0.8763$ on the $5\times 5$ lattice). Defining normalized parameters $\alpha \equiv \delta_{\mathrm{sol}}/\kappa_{\mathrm{eff}}$ and $S_{\mathrm{ren}} \equiv \sqrt{g_{\mathrm{eff}}^{\mathrm{renorm}}/\kappa_{\mathrm{eff}}^3}\,|F_{\mathrm{eff}}|$, a stable bright temporal DKS exists whenever $\alpha > \sqrt{3}$ and $S_{\min}(\alpha) \approx \sqrt{8\alpha}/\pi < S_{\mathrm{ren}} < S_{\mathrm{Hopf}}(\alpha)$.* $\square$

---

### Theorem 4 (Krein-Gapped Transverse-Supermode Stability Against Perimeter Breakup)
*Consider perturbations in paired adjacent chiral edge supermodes $\delta\mathbf{a} = u_{q_0+m} v_+(\tau) e^{-i\omega_m t} + u_{q_0-m} v_-(\tau) e^{+i\omega_m t}$ ($m \ge 1$) around the single-supermode chiral-edge bright soliton $\psi_{\mathrm{sol}}(\tau)\, u_{q_0}$, where $\omega_m = \frac{1}{2}(E_{q_0+m} - E_{q_0-m}) \approx m\Omega_{\mathrm{SR}}$. In the four-wave mixing pair $(q_0+m, q_0-m)$, the large linear super-ring FSR $\pm m\Omega_{\mathrm{SR}}$ cancels identically, leaving the symmetric dispersion curvature*
$$
d_m \equiv \frac{E_{q_0+m} + E_{q_0-m} - 2 E_{q_0}}{2}.
$$
*Because the CW pump $F_{\mathrm{eff}}$ drives only $q_0$, the $(v_+, v_-^*)$ perturbation obeys the Zakharov–Rubenchik transverse Bogoliubov–de Gennes operator*
$$
\mathcal{L}_{\perp}^{(m)} = -\kappa_{\mathrm{eff}}\mathbb{I} - i\begin{pmatrix} H_m & B_0 \\ -B_0^* & -H_m^* \end{pmatrix},
\qquad
H_m = (\delta_{\mathrm{sol}} + d_m) - \frac{D_{2,a}}{2}\partial_\tau^2 - 2 g_{\mathrm{eff}}^{\mathrm{renorm}}|\psi_{\mathrm{sol}}|^2,
\qquad
B_0 = -g_{\mathrm{eff}}^{\mathrm{renorm}}\psi_{\mathrm{sol}}^2.
$$
*For a bright sech soliton of peak $g_{\mathrm{eff}}^{\mathrm{renorm}}|\psi_{\mathrm{sol}}|^2 \approx 2\delta_{\mathrm{sol}}\,\mathrm{sech}^2(\tau/\tau_s)$, the self-adjoint operators $L_+ = H_0 + B_0$ and $L_- = H_0 - B_0$ have exact Pöschl–Teller lowest eigenvalues $\lambda_{\min}(L_+) = -3\delta_{\mathrm{sol}}$ and $\lambda_{\min}(L_-) = 0$. Consequently, whenever the induced chiral edge supermode $q_0$ is chosen in the **anomalous-curvature lower edge branch** such that*
$$
d_m > 3\,\delta_{\mathrm{sol}} \quad \text{(more precisely, } d_m > |\lambda_{\min}(L_+)|\text{)} \qquad \forall\, m \ge 1,
$$
*both $L_+ + d_m \succ 0$ and $L_- + d_m \succ 0$ are strictly positive definite. By Krein positivity, the conservative part of $\mathcal{L}_{\perp}^{(m)}$ has purely imaginary eigenvalues, and **every** transverse supermode perturbation is rigorously damped at the exact cavity decay rate $\operatorname{Re}\lambda_\perp(m) = -\kappa_{\mathrm{eff}} < 0$, completely suppressing snake/neck perimeter breakup.* $\square$

---

## 4. Full-Lattice Quantitative Verification (`verify_all.py`)

All symbolic theorems and full 2D multimode coupled PDE simulations are independently certified by the deterministic script `verify_all.py` (using only `numpy`, `scipy`, and `sympy`; runtime **52.92 s**, exit code `0`, full output logged in `verification_output.txt`).

### 4.1 Fixed Physical Parameters (Never Altered Across Drive Sweeps)
- Lattice: $N_x \times N_y = 5 \times 5$ unit cells ($50$ coupled site rings; $16$ outer perimeter unit cells $= 32$ boundary rings) $\times M = 64$ longitudinal FSR modes ($\mu \in [-32, +31]$) $\times 2$ orthogonal polarizations (TE + TM) $= \mathbf{6{,}400}$ **coupled complex nonlinear modes**.
- Linear QWZ lattice (identical for TE and TM): $J = J_b = 1.0$, $M_0 = M_{0,b} = 2.25$ (cold weak-drive gap $= 0.50\,J$, trivial $C(0) = 0$).
- Kerr & dispersion: uniform focusing Kerr $g = 1.0$, exact isotropic TE/TM XPM ratio $\eta = 1/3$, TE anomalous dispersion $D_{2,a} = +0.0012$, TM normal dispersion $D_{2,b} = -0.0012$.
- Losses & ports: $\kappa_{\mathrm{in}} = 0.0040$, $\kappa_{\mathrm{ex}} = 0.0400$ at input corner $(0,0)$ sublattice $A$, $\kappa_{\mathrm{drop}} = 0.0400$ at opposite drop corner $(4,4)$ sublattice $A$, $\kappa_b = 0.2000$.
- Single-laser fixed detunings & passive splitting ratio: $\delta_b = -4.250000$, $\delta_a = +2.834213$ (targeting the Krein-gapped chiral edge supermode $q_0 = 22$ with $\alpha = 2.8$, $S_{\mathrm{ren}} = 1.56$ at $P_{\mathrm{op}} = 125.0$), $\alpha_b = 1.0$, $\alpha_a = 0.002578$.

### 4.2 Pump-Induced Topological Phase Transition vs Single Drive Power $P$

Exact critical drive power: **$P_c = 0.4630152507$** (exact Dirac closing at $\mathbf{k} = (\pi,\pi)$). High-drive saturation: **$M_{\mathrm{eff}}(\infty) = 0.361111 \in (0, 2J)$**.

| Drive Power $P$ | $I_A^b(P)$ | $I_B^b(P)$ | $M_{\mathrm{eff}}(P)$ | Bulk Gap | $C_{\mathrm{FHS}}(P)$ | Bott $B_{8\times 8}(P)$ | $\max\operatorname{Re}\lambda_{\mathrm{TM}}$ | $\min\mathrm{eig}(\mathcal{M})$ |
|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|
| `0.00` | `0.0000` | `0.0000` | `2.25000` | `0.5000` | `0` | `0` | `-0.2000000000` | `0.00000` |
| `0.20` | `0.5620` | `0.0028` | `2.06358` | `0.1272` | `0` | `0` | `-0.2000000000` | `+0.56202` |
| `0.40` | `0.7187` | `0.0055` | `2.01227` | `0.0245` | `0` | `0` | `-0.2000000000` | `+0.71871` |
| **`0.60`** | `0.8276` | `0.0083` | `1.97689` | `0.0462` | **`+1`** | **`+1`** | `-0.2000000000` | `+0.82763` |
| `2.00` | `1.2493` | `0.0275` | `1.84272` | `0.3146` | **`+1`** | **`+1`** | `-0.2000000000` | `+1.24934` |
| `15.00` | `2.4608` | `0.1982` | `1.49578` | `1.0084` | **`+1`** | **`+1`** | `-0.2000000000` | `+2.46081` |
| `60.00` | `3.9115` | `0.7074` | `1.18198` | `1.6360` | **`+1`** | **`+1`** | `-0.2000000000` | `+3.91146` |
| `125.00` | `4.9973` | `1.3008` | `1.01782` | `1.9644` | **`+1`** | **`+1`** | `-0.2000000000` | `+4.99733` |

Additional topological & stability certifications:
- **Exact $5\times 5$ torus Bott index:** $B_{5\times 5}(P=0.2) = 0 \longrightarrow B_{5\times 5}(P=125.0) = +1$ (note: an odd $5\times 5$ torus excludes $\mathbf{k}=(\pi,\pi)$ from its discrete momentum grid, shifting the finite-size Bott jump above $P_c$, whereas an even $8\times 8$ torus includes $(\pi,\pi)$ and exhibits the exact jump at $P_c = 0.4630$).
- **Open-strip ribbon dispersion ($N_x = 16$, $41$ $k_y$ points):** **0** mid-gap states at $P = 0.2 < P_c$ $\longrightarrow$ **16** mid-gap states forming two counter-propagating chiral edge branches at $P = 125.0 > P_c$.
- **Finite $5\times 5$ open-boundary (OBC) spectrum:** **0** in-gap modes at $P = 0.2$ $\longrightarrow$ **6** chiral edge supermodes inside the induced $1.9644\,J$ bandgap at $P = 125.0$.
- **Finite $5\times 5$ OBC TM BdG stability at $P = 125.0$:** $\max\operatorname{Re}\lambda_{\mathrm{OBC}}^{(b)} = -0.200000000000 = -\kappa_b$ to 12 digits.
- **Chiral unidirectionality of induced mode $q_0 = 22$:** All 16 CCW perimeter bond currents are strictly positive ($\min = +0.03403$, $\text{mean} = +0.04404$), and an in-gap Gaussian probe pulse launched at $(0,0)$ reaches the downstream corner $(4,0)$ with **$16.5\times$ ($12.2\text{ dB}$)** directional contrast over the upstream corner $(0,4)$.
- **Exact Krein-gapped transverse supermode BdG eigenvalues:** For $q_0 = 22$ ($d_1/\kappa_{\mathrm{eff}} = +9.64$, $d_2/\kappa_{\mathrm{eff}} = +34.71$), the longitudinal ($m=0$) soliton BdG spectrum has one neutral Goldstone mode ($-9.43\times 10^{-6}$) with all other modes damped at $\le -\kappa_{\mathrm{eff}} = -0.005006$, and **both** transverse supermode pairs $m = 1, 2$ satisfy $\max\operatorname{Re}\lambda_\perp(m) = -0.005006 = -\kappa_{\mathrm{eff}}$ identically!

### 4.3 Full 6,400-Mode Coupled (TE + TM) Un-Split RK4 PDE Demonstrations
All simulations evolve the **exact un-split 2D coupled TE+TM multimode PDE** (retaining full mutual SPM and XPM back-action on all 50 rings $\times$ 64 longitudinal modes $\times$ 2 polarizations) using 4th-order Runge–Kutta ($\Delta t = 0.12$), initialized from **strictly zero TE field everywhere** ($a_{\mathbf{r},s}(\tau, 0) = 0$ in all 50 rings!) with only a brief quadrature pulse kick at the single corner input port $(0,0)$ during $t \in [0, 120]$, followed by **pure monochromatic CW drive** forever:

1. **`[A]` Pump-Induced Topological Phase ($P = 125.0 > P_c$, $C = +1$, $B = +1$):**
   - **Spontaneous formation & bright temporal soliton at opposite-corner drop port $(4,4)$:** Peak intensity $|a_{\mathrm{drop}}|^2_{\max} = 0.012198$ ($\mathrm{std} = 7.11\times 10^{-6}$), CW background floor $0.000550$ (**$22.2\times$ pulse-to-background contrast**), drop-port non-CW comb power $6.552\times 10^{-4}$.
   - **Exponential confinement of all comb lines ($\mu \neq 0$) to the induced boundary channel:** **$93.046\%$** on the outermost 1-cell perimeter, **$99.999\%$** within the 2-cell boundary strip, and only **$0.0011\%$** at the deep bulk center cell $(2,2)$.
   - **Mutual phase-locking across 37 comb lines ($\mu \in [-18, +18]$, 33 lines within 40 dB of peak sideband):**
     - Steady state ($t \in [2560, 2800]$): **$\min_\mu g^{(1)}(\mu, 0) = 0.999999874861$**, **$\max_\mu \mathrm{std}(\phi_\mu - \phi_0) = 2.578\times 10^{-4}\text{ rad}$**.
     - Transform-limited spectral phase curvature: $\max_{|\mu|\ge 2} |\Delta^2 \phi_\mu| = 2.853\times 10^{-2}\text{ rad}$.
   - **Exact un-split PDE steady-state residual & mutual back-action:** $\|\partial_t a\|_\infty = 1.164\times 10^{-4}$, $\|\partial_t b\|_\infty = 2.534\times 10^{-6}$, self-consistent TE$\to$TM back-action $\max|b - b_{\mathrm{ss}}| = 3.057\times 10^{-3}$.
   - **Full 6,400-mode asymptotic orbital stability:** Injecting broadband random complex noise ($\sigma = 1.5\times 10^{-3}$ per mode, total norm $0.1220$) across **all 6,400 complex modes** at $t = 2800$ yields **$>100\times$ monotonic exponential orbital relaxation** (`1.220e-01` $\to$ `6.639e-02` $\to$ `2.499e-02` $\to$ `5.324e-03` $\to$ `1.281e-03` $\to$ `1.177e-03` over $\Delta t = 1100$), restoring $\min g^{(1)} = 0.999624$.
2. **`[B]` Fixed-Laser Trivial Phase Control ($P = 0.2 < P_c$, $C = 0$, $B = 0$; exact same fixed lattice, laser frequency, splitting ratio, and kick):**
   - Drop-port peak $2.169\times 10^{-10}$, drop-port comb power $8.904\times 10^{-11}$ — **$-68.7\text{ dB}$ suppression** relative to `[A]`. No boundary channel, no temporal soliton, no comb.
3. **`[C]` Gap-Centered Control & `[C2a]/[C2b]` Matched-Detuning Resonant Trivial Supermode Controls (exact same TE pump amplitude $F_{\mathrm{IO}}(P_{\mathrm{op}})$ and kick power as `[A]`, while TM bias $P_b = 0.2 < P_c$ keeps the bulk trivial $C = 0$):**
   - *Gap-centered `[C]` ($\delta_a = \delta_{\mathrm{sol}} - E_{\mathrm{mid}}$, non-resonant):* Drop-port comb power $2.109\times 10^{-11}$ (**$-74.9\text{ dB}$** relative to `[A]`); because `[C]` sits inside the trivial gap without a resonant mode, we do **not** use `[C]` alone as causal isolation.
   - *Matched-detuning band-edge trivial supermode `[C2a]` (mode `25`, $E_{25} = +0.437629$, $\delta_a = \delta_{\mathrm{sol}} - E_{25} = -0.423612$, same relative detuning and TE drive power as `[A]`):* Drop-port contrast $1.0004\times$, comb power $2.095\times 10^{-12}$ (**$-85.0\text{ dB}$** relative to `[A]`, $\min g^{(1)} = 0.023$, no comb).
   - *Matched-detuning strongest-input trivial bulk supermode `[C2b]` (mode `37`, $E_{37} = +2.241673$, largest input weight $w_{\mathrm{in}}=0.1157$, $\delta_a = \delta_{\mathrm{sol}} - E_{37} = -2.227657$, same relative detuning and TE drive power as `[A]`):* Excites delocalized bulk instability with contrast $19.58\times$ and comb power $8.458\times 10^{-3}$, **but completely fails to form a steady, spatially localized, phase-locked chiral edge soliton**—1-cell perimeter confinement collapses to $49.15\%$ (vs. $93.05\%$ in `[A]`), coherence collapses to $\min g^{(1)} = 0.1044$ with phase spread $\max\mathrm{std}(\phi_\mu - \phi_0) = 3.964\text{ rad}$ (vs. $0.999999875$ and $2.58\times 10^{-4}\text{ rad}$ in `[A]`), and the PDE remains strongly non-stationary ($\|\partial_t a\|_\infty = 2.423\times 10^{-2}$ vs. $1.164\times 10^{-4}$ in `[A]`). Together, `[B]`, `[C2a]`, and `[C2b]` verify with matched TE drive power and matched modal detuning that the steady phase-locked edge soliton in `[A]` requires the pump-induced topological boundary channel.
4. **`[D_fixed]` & `[D_retuned]` Missing-Site Boundary Defect ($P = 125.0 > P_c$, $C = +1$; boundary unit cell $(4,2)$ along the chiral path disconnected):**
   - Removing unit cell `(4,2)` lengthens the discrete $5\times 5$ perimeter and shifts the nearest in-gap edge eigenmode from $E_{q_0} = -2.820197$ to $E_{\mathrm{def}} = -2.758368$, a frequency shift $E_{\mathrm{def}} - E_{q_0} = +0.061829 = +12.35\,\kappa_{\mathrm{eff}}$ (more than $12\times$ the edge linewidth).
   - *At the strictly unchanged laser detuning `[D_fixed]` ($\delta_a = +2.834213$, identical to `[A]`):* No soliton forms ($|a_{\mathrm{drop}}|^2_{\max} = 1.243\times 10^{-5}$, contrast $1.0001\times$, comb power $8.788\times 10^{-15}$). Thus on this small $5\times 5$ lattice, fixed-frequency topological defect immunity is **not** realized because the defect detunes the discrete edge supermode out of resonance.
   - *In the re-tuned defect lattice `[D_retuned]` ($\delta_a = \delta_{\mathrm{sol}} - E_{\mathrm{def}}$):* The induced chiral channel routes around the missing boundary cell `(4,2)` and spontaneously locks onto a bright temporal soliton comb at `(4,4)`: peak $0.007438$, CW floor $0.000237$ (**$31.4\times$ contrast**), comb power $4.397\times 10^{-4}$, **$\min g^{(1)} = 0.999969$**, $\max\mathrm{std}(\phi_\mu - \phi_0) = 2.311\times 10^{-3}\text{ rad}$, $\|\partial_t a\|_\infty = 6.162\times 10^{-5}$, $\|\partial_t b\|_\infty = 1.522\times 10^{-6}$ (demonstrating chiral routing and soliton formation in a re-tuned defect lattice rather than fixed-frequency defect immunity).
5. **`[E]` RK4 Step-Size Convergence ($\Delta t = 0.12$ vs $\Delta t = 0.06$ over $T = 120$):**
   - $\max|a(\Delta t=0.12) - a(\Delta t=0.06)| = 2.327\times 10^{-7}$ and $\max|b(\Delta t=0.12) - b(\Delta t=0.06)| = 3.344\times 10^{-9}$, certifying full numerical convergence of the un-split RK4 integrator.

---

## 5. Verified Sources

Every reference below was opened and verified directly during this work:

1. R. Li and W. Zhang, *Topological Optical Frequency Combs*, `arXiv:2609.21375` (2026) — posing paper for PC-012505 (Section 5).
2. K. Sone, M. Ezawa, Y. Ashida, N. Yoshioka, and T. Sagawa, *Nonlinearity-induced topological phase transition characterized by the nonlinear Chern number*, *Nature Physics* **20**, 1164–1170 (2024), `DOI:10.1038/s41567-024-02451-x`, `arXiv:2307.16827`.
3. L. J. Maczewsky, M. Heinrich, M. Kremer, S. K. Ivanov, M. Ehrhardt, F. Martinez, Y. V. Kartashov, V. V. Konotop, L. Torner, D. Bauer, and A. Szameit, *Nonlinearity-induced photonic topological insulator*, *Science* **370**, 701–704 (2020), `DOI:10.1126/science.abd2033`, `arXiv:2010.12250`.
4. T. Dai, Y. Ao, J. Mao, Y. Yang, Y. Zheng, C. Zhai, Y. Li, J. Yuan, B. Tang, Z. Li, J. Luo, W. Wang, X. Hu, Q. Gong, and J. Wang, *Non-Hermitian topological phase transitions controlled by nonlinearity*, *Nature Physics* **20**, 101–108 (2024), `DOI:10.1038/s41567-023-02244-8`.
5. S. Mittal, G. Moille, K. Srinivasan, Y. K. Chembo, and M. Hafezi, *Topological frequency combs and nested temporal solitons*, *Nature Physics* **17**, 1169–1176 (2021), `arXiv:2101.02229`.
6. C. J. Flower, M. Jalali Mehrabad, L. Xu, G. Moille, D. G. Suarez-Forero, O. Örsel, G. Bahl, Y. Chembo, K. Srinivasan, S. Mittal, and M. Hafezi, *Observation of topological frequency combs*, *Science* **384**, 1356–1361 (2024), `arXiv:2401.15547`.
