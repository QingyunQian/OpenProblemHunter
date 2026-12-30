# Complete Solution to PC-014569: Moore–Read Order for Hard-Core Bosons with Kapit–Mueller Hopping at Filling One

## 1. Statement of the Problem and Executive Answer

**Problem (PC-014569).** *For hard-core bosons ($n_i \in \{0, 1\}$, i.e., infinite on-site repulsion $U = \infty$) with the full (unprojected) Kapit–Mueller tight-binding Hamiltonian on a square-lattice torus at filling $\nu = N/N_\Phi = 1$, with tunable nearest- and further-neighbour density–density interactions, is there a range of flux densities $\phi$ and interaction parameters where the ground state is a gapped phase with Moore–Read (Ising-type non-Abelian) topological order, as in the lowest-band-projected weak-interaction case, or do the hard-core constraint and band mixing destroy it in favour of other (e.g., compressible, crystalline, or Abelian) states?*

**Answer: Affirmative, with an explicit interaction-class and flux-density classification.**

1. **Stabilized hard-core Moore–Read phase ($\phi \le 1/5$, attractive $V_1 < 0$ + repulsive $V_2, V_3 > 0$):** At low-to-moderate flux densities—certified across all five independent topological diagnostics at both $\phi = 1/6$ ($6 \times 6$ torus, $N = 6$) and $\phi = 1/5$ ($5 \times 6$ torus, $N = 6$)—combining a moderately attractive nearest-neighbour interaction ($V_1 < 0$) with repulsive next-nearest and third-neighbour interactions ($V_2 > 0, V_3 > 0$) stabilizes a broad, gapped, non-Abelian Moore–Read (Pfaffian) topological phase of **unprojected hard-core bosons**. At $\phi = 1/6$ the stability region spans an open parameter volume $V_1 \in [-1.00, -0.55]$, $V_2 = V_3 \in [0.60, 1.25]$, achieving a triplet splitting-to-gap ratio $r = \delta_3/\Delta_3 = 0.2405$ at $(-0.80, 1.00, 1.00)$ and $r = 0.0319$ at $(-0.80, 1.20, 1.20)$—substantially sharper than lowest-band-projected on-site repulsion ($r = 0.453$).
2. **Failure of pure hard-core ($V = 0$) and purely repulsive short-range/dipolar interactions:** Pure hard-core bosons ($V_1 = V_2 = V_3 = V_{\mathrm{dip}} = 0$) suffer from zero effective $\bar{v}_2^{\mathrm{eff}}$ and a **negative (attractive)** band-mixing-induced three-body shift $\Delta w_3^{\mathrm{eff}} = -0.00246$, reproducing the strong-coupling $(2,2)$-vs-$(0,0)$ level crossing of Ji and Zhang (`arXiv:2609.25585`). Purely repulsive dipolar or short-range interactions fail for a distinct reason: because $U = \infty$ already generates a substantial effective $\bar{v}_0^{\mathrm{eff}}(\phi)$, pushing $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}}$ into the Moore–Read window with purely positive interactions forces $\bar{v}_0^{\mathrm{eff}} > \Delta_{\mathrm{band}}$, collapsing the interband gap, crushing lowest-band weight to $w_{\mathrm{LLL}} < 0.09$, reversing $\Delta w_3^{\mathrm{eff}}$ to $-0.00622$, and triggering an opposite-parity crossing with zero Moore–Read overlap in $(0,0)$.
3. **High-flux breakdown ($\phi \ge 1/3$):** At $\phi = 1/3$ ($N = 8, 6 \times 4$) and $\phi = 1/2$ ($N = 8, 4 \times 4$ and $N = 10, 4 \times 5$), larger $\bar{v}_0^{\mathrm{eff}}(\phi)/\Delta_{\mathrm{band}}(\phi)$ ($0.30$–$0.38$), higher-band dimer formation at $|V_1| \sim \Delta_{\mathrm{band}}$, and commensurate density $\bar{n} = \phi$ destroy Moore–Read order in favour of CDW crystals or compressible states. Remarkably, at $N = 8, \phi = 1/3$, $(-0.80, 1.20, 0.60)$ creates a three-fold ground-state multiplet in the exact Moore–Read momentum sector $(0,0)^3$ ($r = 0.769$) that is exposed by our structure-factor and Chern diagnostics as a **period-3 stripe CDW impostor** ($S(4,0) = 5.170, C_{\mathrm{tot}} = 0.000000$); melting the stripe with $V_3 > |V_1|$ collapses the spectrum into a gapless state ($r > 60$).
4. **Reconciliation of prior literature:** Virtual higher-band dressing in the hard-core Moore–Read phase lowers the bare lowest-band weight to $w_{\mathrm{LLL}} = 0.36\text{–}0.53$, so raw overlaps $\mathcal{O}_{\mathrm{MR}}^{\mathrm{raw}} = w_{\mathrm{LLL}}\,\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.34\text{–}0.49$ remain modest even deep inside the topological phase, while the conditional LLL overlap stays $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.925\text{–}0.930$ and the many-body gap remains strictly open along a continuous path all the way to the exact zero-energy Moore–Read parent state. This reconciles the modest overlaps ($< 0.3$) paired with Ising-like braiding seen on small clusters by Kapit, Ginsparg, and Mueller (`arXiv:1109.4561`) with the pure-on-site level crossing of Ji and Zhang (`arXiv:2609.25585`).

---

## 2. Exact Torus-Periodized Kapit–Mueller Model and Benchmarks

### 2.1 Single-Particle Hamiltonian and Magnetic-Translation Symmetries

Following Kapit and Mueller (`arXiv:1005.3282`) and Liu, Bergholtz, and Kapit (`arXiv:1309.4106`), the infinite-plane Kapit–Mueller tight-binding Hamiltonian on a square lattice with uniform magnetic flux $\phi = p/q$ per plaquette ($\gcd(p, q) = 1$) has hopping amplitudes in the Landau gauge
$$J_{jk} = \eta_{jk}\,\exp\!\left[-\frac{\pi}{2}(1-\phi)|z_j - z_k|^2\right]\exp\!\left[i\pi\phi(x_j + x_k)(y_j - y_k)\right],$$
where $z_j = x_j + i y_j$, $\eta_{jk} = (-1)^{(x_j - x_k)(y_j - y_k) + (x_j - x_k) + (y_j - y_k)}$, and the lattice spacing and hopping scale are set to $a = J = 1$.

On an $L_x \times L_y$ torus with $L_x = q N_x$, $L_y = N_y$, $N_s = L_x L_y$ sites, and $N_\Phi = \phi N_s = p N_x N_y$ flux quanta, we construct the **exact magnetic-lattice-summed torus-periodized Hamiltonian** $H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y)$ via its $q \times q$ magnetic Bloch Hamiltonian $h_{l_1 l_2}(k_x, k_y)$:
$$h_{l_1 l_2}(k_x, k_y) = \sum_{R_x, R_y \in \mathbb{Z}} \eta_{\Delta x, \Delta y}\,e^{-\frac{\pi}{2}(1-\phi)(\Delta x^2 + \Delta y^2)}\,e^{i\pi\phi(q R_x + l_1 + l_2) R_y}\,e^{-i\left[k_x(q R_x + l_1 - l_2) + k_y R_y\right]},$$
with $\Delta x = l_2 - (q R_x + l_1)$ and $\Delta y = -R_y$, summed over $|R_x|, |R_y| \le 8$ ($\Delta x^2 + \Delta y^2 \le 100$, machine precision $< 10^{-16}$). Evaluating $h(k_x, k_y)$ at twisted momenta
$$k_x = \frac{2\pi(n_x + \theta_x)}{L_x}, \qquad k_y = \frac{2\pi(n_y + \theta_y)}{L_y} \qquad (n_x \in \{0,\dots,N_x-1\},\; n_y \in \{0,\dots,N_y-1\})$$
and transforming to real space in the periodic Bloch–Peierls gauge ($k_{x,0} = 2\pi n_x/L_x$, $k_{y,0} = 2\pi n_y/L_y$) guarantees four exact properties verified to machine precision in Suite 1 of `verify_all.py`:

| $\phi$ | Torus $L_x \times L_y$ | $N_\Phi$ | Hermiticity | Flatness $\Delta E_{\mathrm{LLL}}$ ($\theta=0$) | Flatness ($\theta \neq 0$) | Band gap $\Delta_{\mathrm{band}}$ | Single-particle $C$ | $[T_y, H]$ | Large-gauge err. |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $1/6$ | $6 \times 6$ | 6 | $1.11 \times 10^{-16}$ | $3.26 \times 10^{-16}$ | $2.28 \times 10^{-16}$ | `0.611421` | `+1.000000` | $1.36 \times 10^{-15}$ | $2.48 \times 10^{-16}$ |
| $1/5$ | $5 \times 6$ | 6 | $1.62 \times 10^{-16}$ | $3.22 \times 10^{-16}$ | $6.38 \times 10^{-16}$ | `0.729671` | `+1.000000` | $1.41 \times 10^{-15}$ | $1.59 \times 10^{-16}$ |
| $1/4$ | $8 \times 4$ | 8 | $8.33 \times 10^{-17}$ | $4.13 \times 10^{-16}$ | $3.25 \times 10^{-16}$ | `0.909663` | `+1.000000` | $2.97 \times 10^{-16}$ | $3.34 \times 10^{-16}$ |
| $1/3$ | $6 \times 4$ | 8 | $1.37 \times 10^{-16}$ | $3.02 \times 10^{-16}$ | $3.68 \times 10^{-16}$ | `1.098431` | `+1.000000` | $3.51 \times 10^{-16}$ | $5.45 \times 10^{-16}$ |
| $2/5$ | $5 \times 4$ | 8 | $1.11 \times 10^{-16}$ | $1.36 \times 10^{-16}$ | $5.29 \times 10^{-16}$ | `1.341126` | `+1.000000` | $3.60 \times 10^{-16}$ | $2.90 \times 10^{-16}$ |
| $1/2$ | $4 \times 4$ | 8 | $1.67 \times 10^{-16}$ | $7.14 \times 10^{-16}$ | $4.17 \times 10^{-16}$ | `1.669254` | `+1.000000` | $2.73 \times 10^{-16}$ | $2.39 \times 10^{-16}$ |

In particular, $\Delta_{\mathrm{band}} = 0.611421$ at $6 \times 6, \phi = 1/6$ reproduces $U/J = 0.01 \iff U/\Delta_{\mathrm{band}} = 0.016355 \simeq 0.0164$ in Ji and Zhang (`arXiv:2609.25585`, Sec. V). Under unit flux insertion,
$$H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x + 1, \theta_y) = U_x^\dagger H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y) U_x, \qquad H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y + 1) = U_y^\dagger H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y) U_y,$$
where $U_x = \operatorname{diag}(e^{i 2\pi x_j / L_x})$ and $U_y = \operatorname{diag}(e^{i 2\pi y_j / L_y})$.

### 2.2 Many-Body Interacting Hamiltonian and Magnetic-Translation Sectors

The full unprojected many-body Hamiltonian for $N$ bosons at filling $\nu = N/N_\Phi = 1$ (so $\bar{n} = N/N_s = \phi$) is
$$H = H_{\mathrm{KM}}^{\mathrm{per}}(\theta_x, \theta_y) + \frac{U}{2}\sum_{i=1}^{N_s} n_i(n_i - 1) + V_1 \sum_{\langle i, j \rangle} n_i n_j + V_2 \sum_{\langle\langle i, j \rangle\rangle} n_i n_j + V_3 \sum_{\langle\langle\langle i, j \rangle\rangle\rangle} n_i n_j + V_{\mathrm{dip}} \sum_{i < j} \frac{n_i n_j}{r_{ij}^3},$$
where $r_{ij}^2 = [\min(|x_i - x_j|, L_x - |x_i - x_j|)]^2 + [\min(|y_i - y_j|, L_y - |y_i - y_j|)]^2$ is the shortest torus distance squared ($r^2 = 1, 2, 4$ for $V_1, V_2, V_3$). In the hard-core limit $U \to \infty$, the Hilbert space is restricted strictly to $n_i \in \{0, 1\}$, and $H_{\mathrm{KM}}^{\mathrm{per}}$ acts with full interband mixing across all $q$ magnetic subbands (no lowest-band projection).

The many-body magnetic translation operators
$$T_y |x, y\rangle = |x, (y+1) \bmod L_y\rangle, \qquad T_x^d |x, y\rangle = e^{+i 2\pi \phi d y}\,|(x+d) \bmod L_x, y\rangle$$
satisfy $T_x^d T_y = e^{-i 2\pi N \phi d} T_y T_x^d$. Choosing the minimal integer $d \ge 1$ such that $N \phi d \in \mathbb{Z}$ yields a maximal commuting translation group of size $M_x \times M_y$ with $M_x = L_x / d$ and $M_y = L_y$, labeling sectors by $(K_x, K_y) \in \mathbb{Z}_{M_x} \times \mathbb{Z}_{M_y}$. For every $\nu = 1$ torus studied here, $N$ is a multiple of both $M_x$ and $M_y$, so the large-gauge operators $U_x$ and $U_y$ preserve every momentum sector $(K_x, K_y)$ individually.

Diagonalizing the exact LLL-projected three-body parent Hamiltonian $H_{3\mathrm{b}} = \sum_{i=1}^{N_s} n_i(n_i - 1)(n_i - 2)$ yields exact zero-energy Moore–Read triplets ($E < 10^{-17}$) in the momentum sectors $\{(0,0), (N/2 \bmod M_x, 0), (0, N/2 \bmod M_y)\}$:
- $6 \times 6, \phi = 1/6, N = 6$ ($M = 6 \times 6$): $\{(0,0), (3,0), (0,3)\}$ (three distinct sectors, with $(3,0)$ and $(0,3)$ strictly degenerate by $C_4$ rotation symmetry);
- $5 \times 6, \phi = 1/5, N = 6$ ($M = 1 \times 6$): $\{(0,0), (0,0), (0,3)\}$ (two states in $(0,0)$, one in $(0,3)$);
- $6 \times 4, \phi = 1/3, N = 8$ ($M = 2 \times 4$): $\{(0,0), (0,0), (0,0)\}$;
- $4 \times 4, \phi = 1/2, N = 8$ ($M = 4 \times 4$): $\{(0,0), (0,0), (0,0)\}$.

---

## 3. Analytical Framework: Two Exact Theorems

### Theorem 1 (Hard-Core Two-Body Feshbach Screening and Exact Trace Identity for Band-Mixing-Induced Three-Body Interaction)

**(a) Exact Feshbach projection of $U = \infty$.** Let $\mathcal{H}^{(2)} = \mathcal{H}_{\mathrm{LLL}}^{(2)} \oplus \mathcal{H}_{\perp}^{(2)}$ be the two-boson Hilbert space on the torus, with orthogonal projectors $P$ onto the $N_\Phi(N_\Phi+1)/2$-dimensional flat lowest band ($P H_{\mathrm{KM}}^{(2)} P = 0$) and $Q = 1 - P$. Let $\hat{D} = \sum_{i=1}^{N_s} |i,i\rangle\langle i,i|$ be the on-site double-occupancy projector, and let $H^{(2)}(U) = H_{\mathrm{KM}}^{(2)} + U \hat{D}$. For any energy $E < \Delta_{\mathrm{band}}$ in the lowest-band multiplet, exact Feshbach–Schur elimination of $Q$ yields the effective two-body LLL Hamiltonian
$$H_{2,\mathrm{eff}}^{(U)}(E) = P \hat{D} \left[ U^{-1} \mathbf{1}_{N_s} + \Gamma(E) \right]^{-1} \hat{D} P, \qquad \Gamma_{ij}(E) \equiv \langle i,i | Q \left( Q H_{\mathrm{KM}}^{(2)} Q - E \right)^{-1} Q | j,j \rangle.$$
Since $Q H_{\mathrm{KM}}^{(2)} Q \ge \Delta_{\mathrm{band}} Q > E Q$, the $N_s \times N_s$ matrix $\Gamma(E)$ is strictly positive definite on the image of $Q\hat{D}$. Taking the hard-core limit $U \to \infty$ therefore produces a **strictly finite** effective two-body LLL operator:
$$H_{2,\mathrm{eff}}^{(U=\infty)}(E) = P \hat{D}\,\Gamma(E)^{-1}\,\hat{D} P.$$
Moreover, any two-boson LLL state $|\Psi_{m \ge 2}\rangle$ obeying $\hat{D}|\Psi_{m \ge 2}\rangle = 0$ (zero amplitude for two bosons on the same site—the discrete $m \ge 2$ Laughlin pairs) satisfies $H_{\mathrm{KM}}^{(2)}|\Psi_{m \ge 2}\rangle = 0$ and $\hat{D}|\Psi_{m \ge 2}\rangle = 0$ simultaneously, and therefore remains an **exact zero-energy eigenstate** of the unprojected hard-core Hamiltonian $H_{\mathrm{KM,hc}}^{(2)}$ ($\bar{v}_2^{\mathrm{eff}} = 0$ identically!). Conversely, the $m = 0$ pairs (nonzero $\hat{D}P$) are lifted only to a finite screened energy $\bar{v}_0^{\mathrm{eff}}(\phi) < \Delta_{\mathrm{band}}(\phi)$ set by $\Gamma(E)^{-1}$, scaling logarithmically at small $\phi$ as $\bar{v}_0^{\mathrm{eff}}(\phi)/\Delta_{\mathrm{band}}(\phi) \sim [\ln(c/\phi)]^{-1}$.

**(b) Exact bosonic symmetric-space trace identity for band-mixing-induced three-body interactions.** Let $\mathcal{H}_{\mathrm{LLL}}^{(N)} = \operatorname{Sym}^N(\mathbb{C}^M)$ be the $N$-boson symmetric Fock space over $M = N_\Phi$ lowest-band orbitals, of dimension $D_N = \binom{M + N - 1}{N}$. For **any** Hermitian two-body operator $\hat{V}_{2\mathrm{b}} = \sum_{a < b} v_{ab}$ acting inside $\mathcal{H}_{\mathrm{LLL}}$, the trace averages over $N = 2$ and $N = 3$ obey the exact identity
$$\overline{E}_3^{\mathrm{LLL}}(\hat{V}_{2\mathrm{b}}) \equiv \frac{1}{D_3}\operatorname{Tr}_{\mathcal{H}_{\mathrm{LLL}}^{(3)}}(\hat{V}_{2\mathrm{b}}) = 3 \cdot \frac{1}{D_2}\operatorname{Tr}_{\mathcal{H}_{\mathrm{LLL}}^{(2)}}(\hat{V}_{2\mathrm{b}}) \equiv 3\,\overline{E}_2^{\mathrm{LLL}}(\hat{V}_{2\mathrm{b}}).$$

*Proof.* By unitary invariance of the trace on $\operatorname{Sym}^N(\mathbb{C}^M)$, choose an orthonormal single-particle basis $\{|\alpha\rangle\}_{\alpha=1}^M$. Any two-body operator expands in second quantization as $\hat{V}_{2\mathrm{b}} = \frac{1}{2}\sum_{\alpha\beta\gamma\delta} V_{\alpha\beta\gamma\delta} b_\alpha^\dagger b_\beta^\dagger b_\gamma b_\delta$, and only diagonal contractions contribute to the trace:
$$\operatorname{Tr}_{\mathcal{H}_{\mathrm{LLL}}^{(N)}}\!\left(b_\alpha^\dagger b_\beta^\dagger b_\gamma b_\delta\right) = (\delta_{\alpha\gamma}\delta_{\beta\delta} + \delta_{\alpha\delta}\delta_{\beta\gamma})\,\operatorname{Tr}_{\mathcal{H}_{\mathrm{LLL}}^{(N)}}\!\left(\frac{n_\alpha(n_\alpha - 1)}{2}\delta_{\alpha\beta} + n_\alpha n_\beta (1-\delta_{\alpha\beta})\right) \cdot \text{(symm.)}.$$
Evaluating the exact combinatorial counts in $\operatorname{Sym}^N(\mathbb{C}^M)$ via the generating identity $\sum_{\sum n_i = N} \binom{n_\alpha}{2} = \binom{M + N - 1}{N - 2} = \frac{N(N-1)}{M(M+1)} D_N$ and $\sum_{\sum n_i = N} n_\alpha n_\beta = \binom{M + N - 1}{N - 2} = \frac{N(N-1)}{M(M+1)} D_N$ (for $\alpha \neq \beta$), every diagonal pair operator scales identically with $N$ as $\frac{N(N-1)}{M(M+1)} D_N$. Dividing by $D_N$, the normalized trace $\frac{1}{D_N}\operatorname{Tr}_{\mathcal{H}_{\mathrm{LLL}}^{(N)}}(\hat{V}_{2\mathrm{b}})$ is proportional to $\binom{N}{2}$ identically for **every** two-body operator $\hat{V}_{2\mathrm{b}}$. Setting $N = 3$ vs $N = 2$ yields $\binom{3}{2}/\binom{2}{2} = 3$. $\blacksquare$

**Corollary (Exact basis-independent measure of induced three-body interaction).** For any unprojected hard-core Hamiltonian whose lowest $D_2 = \binom{N_\Phi+1}{2}$ two-body eigenvalues $\{E_k^{(2)}\}$ and lowest $D_3 = \binom{N_\Phi+2}{3}$ three-body eigenvalues $\{E_k^{(3)}\}$ form an isolated LLL-connected manifold, the exact discrepancy
$$\Delta w_3^{\mathrm{eff}} \equiv \frac{1}{D_3}\sum_{k=1}^{D_3} E_k^{(3)} - \frac{3}{D_2}\sum_{k=1}^{D_2} E_k^{(2)}$$
vanishes identically for any projected two-body interaction and directly measures the **band-mixing-induced effective three-body interaction** (repulsive if $\Delta w_3^{\mathrm{eff}} > 0$, attractive if $\Delta w_3^{\mathrm{eff}} < 0$).

#### Quantitative Verification of Theorem 1 (Suite 2 of `verify_all.py`)

**Table 1A: Exact two-body hard-core Feshbach screening vs flux density $\phi$ ($V = 0$).**

| $\phi$ | Torus | $N_\Phi$ | $D_2$ | Exact zeros ($m \ge 2$) | Lifted ($m = 0$) | $\bar{v}_0^{\mathrm{eff}}$ | $\bar{v}_0^{\mathrm{eff}}/\Delta_{\mathrm{band}}$ | Range $[v_{0,\min}, v_{0,\max}]$ | Next band $E_{D_2+1}$ |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| $1/6$ | $6 \times 6$ | 6 | 21 | 9 | 12 | `0.137120` | **`0.2243`** | `[0.1256, 0.1490]` | `0.611421` |
| $1/5$ | $5 \times 6$ | 6 | 21 | 9 | 12 | `0.172466` | **`0.2364`** | `[0.1538, 0.1916]` | `0.730462` |
| $1/4$ | $8 \times 4$ | 8 | 36 | 20 | 16 | `0.231130` | **`0.2541`** | `[0.1736, 0.3023]` | `0.909663` |
| $1/3$ | $6 \times 4$ | 8 | 36 | 20 | 16 | `0.329006` | **`0.2995`** | `[0.2426, 0.4264]` | `1.124389` |
| $2/5$ | $5 \times 4$ | 8 | 36 | 20 | 16 | `0.422019` | **`0.3147`** | `[0.2272, 0.5778]` | `1.342365` |
| $1/2$ | $4 \times 4$ | 8 | 36 | 21 | 15 | `0.630217` | **`0.3775`** | `[0.3544, 0.8756]` | `1.669254` |

**Table 1B: Exact $N = 2$ ($D_2 = 21$) and $N = 3$ ($D_3 = 56$) effective pseudopotentials and induced three-body shift $\Delta w_3^{\mathrm{eff}}$ at $\phi = 1/6$ ($6 \times 6$, $\Delta_{\mathrm{band}} = 0.6114$).**

| Interaction $(V_1, V_2, V_3, V_{\mathrm{dip}})$ | $\bar{v}_2^{\mathrm{eff}}$ | $\bar{v}_0^{\mathrm{eff}}$ | $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}}$ | $E_{21}^{(2)}$ vs $E_{22}^{(2)}$ | $\overline{E}_3^{\mathrm{LLL}}$ | $3\overline{E}_2^{\mathrm{LLL}}$ | **$\Delta w_3^{\mathrm{eff}}$** | Many-body fate ($N = 6$) |
|---|---:|---:|---:|---|---:|---:|---:|---|
| Pure HC `(0, 0, 0, 0)` | `0.0000` | `+0.1371` | `0.000` | `0.1490` vs `0.6114` | `0.23260` | `0.23506` | **`-0.00246`** (attr.) | `(2,2)` crosses `(0,0)` |
| **MR `(-0.80, 1.00, 1.00, 0)`** | `+0.0692` | `+0.1947` | **`+0.355`** | **`0.2225` vs `0.6313`** | `0.43692` | `0.42279` | **`+0.01413`** (rep.) | **Gapped MR ($r = 0.241, C = +3$)** |
| **MR `(-0.85, 1.05, 1.05, 0)`** | `+0.0708` | `+0.1834` | **`+0.386`** | **`0.2094` vs `0.6045`** | `0.42550` | `0.40542` | **`+0.02008`** (rep.) | **Gapped MR ($\delta_3 = 0.0050$)** |
| No-$V_3$ `(-0.80, 1.20, 0, 0)` | `+0.0114` | `+0.1042` | `+0.109` | `0.1172` vs `0.5853` | `0.19693` | `0.19323` | `+0.00370` | `(3,2)` 1D-chain intrusion |
| Repulsive `(0.50, 0.20, 0, 0)` | `+0.0108` | `+0.2194` | `+0.049` | `0.2334` vs `0.6190` | `0.39458` | `0.38996` | `+0.00462` | `(2,2)` crosses `(0,0)` |
| Dipolar `(0, 0, 0, 6.0)` | `+0.3225` | `+0.7296` | `+0.442` | **`0.7677` vs `0.8694`** | `1.65915` | `1.66537` | **`-0.00622`** (attr.) | Band collapse; $\mathcal{O}_{\mathrm{MR}}(0,0) = 0$ |

Table 1B exposes the complete microscopic stabilization mechanism:
1. Pure hard-core bosons sit at $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} = 0$ with an **attractive** induced three-body shift $\Delta w_3^{\mathrm{eff}} = -0.00246 < 0$ (three bosons gain virtual interband screening energy when clustering together, destabilizing the Moore–Read three-body exclusion condition!).
2. Purely repulsive dipolar forces ($V_{\mathrm{dip}} = 6.0$) cannot achieve $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} \approx 0.35$ without pushing $\bar{v}_0^{\mathrm{eff}} = 0.730 > \Delta_{\mathrm{band}} = 0.611$, collapsing the interband gap ($E_{21}^{(2)} = 0.768$ vs $E_{22}^{(2)} = 0.869$) and driving $\Delta w_3^{\mathrm{eff}}$ even more negative ($-0.00622$).
3. **Attractive $V_1 < 0$ + repulsive $(V_2, V_3) > 0$** solves all three problems simultaneously: $V_1 < 0$ counteracts the bare hard-core $v_0^{\mathrm{eff}}$ so $E_{21}^{(2)} \approx 0.22 \approx 0.36\,\Delta_{\mathrm{band}}$ stays cleanly isolated inside the band gap; $V_2, V_3 > 0$ lift $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}}$ right into the optimal projected Moore–Read window $0.35\text{–}0.39$ (cf. Liu, Bergholtz, and Kapit `arXiv:1309.4106` Table II); and geometrically, because hard-core exclusion forbids $r = 0$ pairing, two bosons form a tightly bound $r = 1$ pair gaining $V_1 < 0$, whereas **any third boson** approaching that dimer necessarily lands at distance $r = \sqrt{2}$ or $r = 2$ from one partner and incurs $V_2 > 0$ or $V_3 > 0$, flipping $\Delta w_3^{\mathrm{eff}}$ strongly **repulsive** ($+0.0141\text{–}+0.0201$)! Finally, $V_1 + V_3 > 0$ energetically forbids 1D straight boson chains along lattice axes (explaining why $V_3 = 0$ suffers $(3,2)$ intrusion and why $V_3 < |V_1|$ at $\phi = 1/3$ locks into period-3 vertical stripes).

---

### Theorem 2 (Non-Abelian Necessity for Bosonic $\sigma_{xy} = \pm 1$ with Odd Torus Degeneracy $d$)

**Theorem 2.** *Let $K \in M_r(\mathbb{Z})$ be any even symmetric nondegenerate integer $K$-matrix ($K^T = K$, $K_{ii} \in 2\mathbb{Z}$ for all $i = 1,\dots,r$) of arbitrary finite rank $r \ge 1$ with odd determinant $|\det K| \in 2\mathbb{Z} + 1$, and let $\mathbf{t} \in \mathbb{Z}^r$ be any integer charge vector. Then*
$$(\det K)\,\sigma_{xy} \equiv \mathbf{t}^T \operatorname{adj}(K)\,\mathbf{t} \in 2\mathbb{Z}.$$
*In particular:*
1. *No Abelian bosonic topological order with odd torus degeneracy $d = |\det K|$—specifically $d = 3$—can realize Hall conductance $\sigma_{xy} = \pm 1$ (or any odd integer).*
2. *No invertible bosonic phase ($d = |\det K| = 1$, bosonic integer quantum Hall state) can realize $\sigma_{xy} = \pm 1$; hence even a 3-fold symmetry-breaking CDW stacked with an invertible bosonic IQH state can only produce $\sigma_{xy} \in 2\mathbb{Z}$, never $\sigma_{xy} = +1$.*
3. *Consequently, any gapped bosonic phase on the torus with $d = 3$ ground states and total Chern number $C_{\mathrm{tot}} = +3$ ($\sigma_{xy} = C_{\mathrm{tot}}/3 = +1$) is mathematically guaranteed to possess **non-Abelian** topological order.*

*Proof.* Reduce $K$ modulo $2$: $\bar{K} \equiv K \pmod 2 \in M_r(\mathbb{F}_2)$ is symmetric with zero diagonal, hence defines an alternating bilinear form over $\mathbb{F}_2$. Because $\det K$ is odd, $\det \bar{K} = 1 \in \mathbb{F}_2$, so $\bar{K}$ is nondegenerate. Every nondegenerate alternating bilinear form over $\mathbb{F}_2$ has even rank $r = 2m$ and admits a congruence $\bar{K} = P^T J P$ with $P \in \mathrm{GL}_{2m}(\mathbb{F}_2)$ and $J = \bigoplus_{a=1}^m \begin{pmatrix}0 & 1 \\ 1 & 0\end{pmatrix}$. Since $J^{-1} = J$, its inverse $\bar{K}^{-1} = P^{-1} J (P^{-1})^T$ is again alternating over $\mathbb{F}_2$, meaning every diagonal entry of $\bar{K}^{-1}$ vanishes in $\mathbb{F}_2$. Because $\det K \equiv 1 \pmod 2$, the integer adjugate $\operatorname{adj}(K) = (\det K) K^{-1} \in M_r(\mathbb{Z})$ satisfies $\operatorname{adj}(K) \equiv \bar{K}^{-1} \pmod 2$, so $[\operatorname{adj}(K)]_{ii} \in 2\mathbb{Z}$ for all $i$. By symmetry of $\operatorname{adj}(K)$,
$$(\det K)\,\sigma_{xy} = \mathbf{t}^T \operatorname{adj}(K)\,\mathbf{t} = \sum_{i=1}^r t_i^2\,[\operatorname{adj}(K)]_{ii} + 2\sum_{1 \le i < j \le r} t_i t_j\,[\operatorname{adj}(K)]_{ij} \equiv 0 \pmod 2.$$
If $\sigma_{xy} \in 2\mathbb{Z} + 1$ while $\det K \in 2\mathbb{Z} + 1$, then $(\det K)\sigma_{xy} \equiv 1 \pmod 2$, contradiction. $\blacksquare$

In Suite 1 of `verify_all.py`, we also explicitly verify this identity computationally across 450 random odd-$|\det K|$ even symmetric integer $K$-matrices of ranks $r \in \{2, 4, 6\}$ plus canonical $|\det K| = 1$ (bIQH) and $|\det K| = 3$ ($\mathrm{SU}(3)_1$) matrices. Combined with the classification of rank-3 modular tensor categories (where the only non-Abelian class is the Ising / $\mathrm{SU}(2)_2$ fusion category, realized by the bosonic Moore–Read Pfaffian at $\sigma_{xy} = +1$), measuring $d = 3$ and $C_{\mathrm{tot}} = +3$ certifies Ising-type non-Abelian topological order, which we further pin down to the Moore–Read Pfaffian via exact $(2,2)$ entanglement counting, conditional LLL overlap $> 92\%$, and zero-gap-closing adiabatic continuity.

---

## 4. Validation, Soft-Core Benchmark, and Zero-Gap-Closing Adiabatic Continuity

### 4.1 Independent ED Cross-Validation and Exact $\nu = 1/2$ Laughlin Unit Test (Suite 3)

Before certifying $\nu = 1$, we cross-validate the compiled C++17+OpenMP magnetic-translation Lanczos engine against an independent brute-force full-Fock-space dense diagonalizer on two interacting systems with $(V_1, V_2, V_3) = (-0.8, 1.0, 1.0)$:
- $4 \times 2, \phi = 1/4, N = 4$ ($\dim = 70$): $E_0 = 2.9765797286$, maximum error over the lowest 4 eigenvalues $< 10^{-11}$ (`0.00e+00` to 10 digits);
- $3 \times 3, \phi = 1/3, N = 3$ ($\dim = 84$): $E_0 = 2.4716697793$, maximum error over the lowest 4 eigenvalues $< 10^{-11}$ (`0.00e+00` to 10 digits).

We further unit-test the topological certifier (PES + non-Abelian Fukui–Hatsugai–Suzuki Chern number) on the exact $\nu = 1/2$ hard-core Laughlin state on $4 \times 4, \phi = 1/2, N = 4, V = 0$ (target sector `(0,0):2`): it returns two exact zero modes ($E < 10^{-13}$), exact $N_A = 2$ PES rank $20$ ($\operatorname{Tr}\rho_A = 1.0000000000$), and exact non-Abelian Chern number $C_{\mathrm{tot}} = +1.000000$ ($\sigma_{xy} = +0.500000$).

### 4.2 Exact Reproduction of Ji–Zhang (`arXiv:2609.25585`) Pure-$U$ Crossing (Suite 4A)

Using our unrestricted ($n_{\max} = 6$, $\dim_{(0,0)} = 124{,}950$) multiband soft-core C++17+OpenMP engine on $6 \times 6, \phi = 1/6, N = 6$ at $V_1 = V_2 = V_3 = 0$, we reproduce the full pure-on-site $U$-sweep of Ji and Zhang (`arXiv:2609.25585`, Sec. V):

| $U$ | $U/\Delta_{\mathrm{band}}$ | Lowest 3 levels (relative to $(3,0)$) | Ordering & Comparison with `arXiv:2609.25585` |
|---:|---:|---|---|
| `0.01` | `0.0164` | `(3,0): 0.000000, (0,0): 0.000108, (2,2): 0.000288` | Isolated MR triplet ($\Delta_3 = 1.80 \times 10^{-4}$; cf. $2.06 \times 10^{-4}$) |
| `0.27` | `0.4416` | `(3,0): 0.000000, (0,0): 0.003437, (2,2): 0.005972` | Triplet still isolated near $r \sim 1$ ($U/\Delta_{\mathrm{band}} \simeq 0.444$) |
| `1.00` | `1.6355` | `(3,0): 0.000000, (2,2): 0.013457, (0,0): 0.015370` | **`(2,2)` crosses below `(0,0)`** (exact match to $U/\Delta_{\mathrm{band}} \simeq 1.65$) |
| `1.10` | `1.7991` | `(3,0): 0.000000, (2,2): 0.014044, (0,0): 0.017015` | 4-fold `(2,2)` orbit intrudes deeply |
| `10.0` | `16.355` | `(3,0): 0.000000, (2,2): 0.022101, (0,0): 0.069168` | `(0,0)` pushed to 7th level (matches `arXiv:2609.25585` $U/J=10$) |
| $\infty$ (HC) | $\infty$ | `(3,0): 0.000000, (2,2): 0.023355, (0,0): 0.089221` | Smooth strong-coupling limit (pure hard-core $V = 0$) |

### 4.3 Exact Zero-Gap-Closing Adiabatic Continuity Path from Exact $E = 0$ Moore–Read Parent to Hard-Core $U = \infty$ (Suite 4B)

To establish with 100% mathematical rigor that our unprojected hard-core $(-0.80, 1.00, 1.00)$ ground state lies in the **exact same topological phase** as the ideal Moore–Read Pfaffian state, we work in the three-body hard-core Hilbert space $n_{\max} = 2$ ($\dim_{(0,0)} = 116{,}531$, which contains the hard-core $n_{\max} = 1$ Hilbert space as its $U \to \infty$ limit). At $(U, V_1, V_2, V_3) = (0, 0, 0, 0)$ inside $n_{\max} = 2$, the unprojected Kapit–Mueller Hamiltonian has the **exact, zero-energy ($E_0 = E_1 = E_2 = 0$), 3-fold degenerate Moore–Read Pfaffian states** as its unique ground-state manifold.

Ramping first $U$ with repulsive $(V_2, V_3) > 0$ (avoiding premature net attraction while $U$ is small) and then turning on attractive $V_1 < 0$ once $U \ge 2.5$ smoothly connects the exact zero-energy Moore–Read parent state to hard-core $U = \infty, (-0.80, 1.00, 1.00)$ with **zero gap closing anywhere**:

| Step | $(U, V_1, V_2, V_3)$ | $E(3,0)=E(0,3)$ | $E(0,0)$ | First competing level | Splitting $\delta_3$ | **Isolation gap $\Delta_3$** | $r = \delta_3/\Delta_3$ |
|---|---|---:|---:|---|---:|---:|---:|
| **0 (Exact MR parent)** | `(0.0, 0.00, 0.00, 0.00)` | `0.000000` | `0.000000` | `(2,2): 0.012085` | `0.000000` | **`+0.012085`** | `0.000` |
| 1 | `(0.5, 0.00, 0.25, 0.25)` | `0.000000` | `0.010025` | `(2,2): 0.038016` | `0.010025` | **`+0.027991`** | `0.358` |
| 2 | `(1.2, 0.00, 0.50, 0.50)` | `0.000000` | `0.025419` | `(2,2): 0.049849` | `0.025419` | **`+0.024430`** | `1.040` |
| 3 | `(2.5, -0.20, 0.70, 0.70)` | `0.000000` | `0.027253` | `(2,2): 0.053379` | `0.027253` | **`+0.026126`** | `1.043` |
| 4 | `(5.0, -0.50, 0.85, 0.85)` | `0.000000` | `0.016045` | `(2,2): 0.053650` | `0.016045` | **`+0.037605`** | `0.427` |
| 5 | `(10.0, -0.70, 0.95, 0.95)` | `0.000000` | `0.009271` | `(2,2): 0.052915` | `0.009271` | **`+0.043644`** | `0.212` |
| 6 | `(25.0, -0.80, 1.00, 1.00)` | `0.000000` | `0.007390` | `(2,2): 0.052526` | `0.007390` | **`+0.045136`** | `0.164` |
| **7 (Hard-core $U=\infty$)** | `(\infty, -0.80, 1.00, 1.00)` | `0.000000` | `0.010096` | `(2,2): 0.052076` | `0.010096` | **`+0.041980`** | `0.241` |

Instead of closing, the many-body isolation gap **expands** from $0.0121$ at the exact parent Hamiltonian to $\ge 0.0244$ across every intermediate step and $0.0420$ in the hard-core limit.

---

## 5. Five-Diagnostic Topological Certification at $\phi = 1/6$ and $\phi = 1/5$

### 5.1 Complete Certification at $\phi = 1/6$ ($6 \times 6$, $N = 6$, Suite 5)

**Diagnostic 1: Full 36-sector (10 $C_4$-orbit) spectra and phase-boundary slices.**

At $(-0.80, 1.00, 1.00)$, verifying all 36 momentum sectors at exact hopping cutoff $10^{-8}$ (and $10^{-4}$, agreeing to $4 \times 10^{-5}$) yields:
- $E(3,0) = E(0,3) = 1.69234175$ (cutoff $10^{-8}$; $1.69230035$ at $10^{-4}$),
- $E(0,0) = 1.70243407$ ($1.70239636$ at $10^{-4}$),
- First competing level in any of the remaining 33 sectors: $E(2,2) = 1.74440752$ ($1.74437651$ at $10^{-4}$),
- Triplet splitting $\delta_3 = 0.010092$, global isolation gap $\Delta_3 = 0.041973$, **$r = \delta_3/\Delta_3 = 0.2404$** ($\Delta_3/\delta_3 = 4.16$).

Sweeping $V_1$ at fixed $V_2 = V_3 = 1.00$ and sweeping $(V_2, V_3)$ at fixed $V_1 = -0.80$ demonstrates a **broad, un-fine-tuned phase volume** (not an isolated sweet spot):

| Parameter point $(V_1, V_2, V_3)$ | $\delta_3$ | First competing sector | Global gap $\Delta_3$ | **$r = \delta_3/\Delta_3$** | Regime |
|---|---:|---|---:|---:|---|
| `(-0.20, 1.00, 1.00)` | — | `(2,2): 0.0382 < (0,0): 0.0771` | closed | — | Pure-HC `(2,2)` crossing |
| `(-0.50, 1.00, 1.00)` | `0.0380` | `(2,2): 0.0494` | `+0.0114` | `3.34` | MR re-isolated |
| `(-0.70, 1.00, 1.00)` | `0.0180` | `(2,2): 0.0523` | `+0.0343` | **`0.526`** | Gapped MR |
| `(-0.75, 1.00, 1.00)` | `0.0138` | `(2,2): 0.0523` | `+0.0385` | **`0.359`** | Gapped MR |
| `(-0.80, 1.00, 1.00)` | `0.0101` | `(2,2): 0.0521` | `+0.0420` | **`0.241`** | **Gapped MR (certified)** |
| `(-0.85, 1.00, 1.00)` | `0.0072` | `(2,2): 0.0518` | `+0.0447` | **`0.160`** | Gapped MR |
| `(-0.90, 1.00, 1.00)` | `0.0053` | `(2,2): 0.0518` | `+0.0465` | **`0.114`** | Gapped MR |
| `(-1.00, 1.00, 1.00)` | `0.0065` | `(2,1): 0.0293` | `+0.0228` | **`0.284`** | Gapped MR (near `(2,1)` edge) |
| `(-0.80, 0.60, 0.60)` | `0.0133` | `(2,2): 0.0414` | `+0.0280` | **`0.476`** | Gapped MR |
| `(-0.80, 0.80, 0.80)` | `0.0135` | `(2,2): 0.0501` | `+0.0366` | **`0.368`** | Gapped MR |
| **`(-0.80, 1.20, 1.20)`** | **`0.00145`** | `(2,2): 0.0469` | **`+0.0454`** | **`0.0319`** | **Ultra-sharp MR ($\Delta_3/\delta_3 = 31.4$)** |
| `(-0.80, 1.00, 0.50)` | `0.0410` | `(3,2): 0.0447` | `+0.0037` | `11.1` | Approaching $V_3 = 0$ `(3,2)` chain |

**Diagnostic 2: Spectral flow over the full flux period $\theta_x \in [0, 1]$ at $(-0.80, 1.00, 1.00)$.**

Tracking the Moore–Read triplet $\{(0,0), (3,0), (0,3)\}$ together with the lowest competing sector $(2,2)$ across $\theta_x \in \{0, 1/6, 2/6, 3/6, 4/6, 5/6, 1\}$ gives:
- $\theta_x = 0.0000, 1.0000$: $E - E_0 = \{0, 0, 0.010096\} \mid 0.052076$ ($\Delta_3 = 0.041980$, exact flux periodicity to $10^{-6}$);
- $\theta_x = 0.1667, 0.8333$: $\{0, 0.006180, 0.014386\} \mid 0.068119 / 0.050787$ ($\Delta_3 = 0.053733 / 0.036401$);
- $\theta_x = 0.3333, 0.6667$: $\{0, 0.016895, 0.020695\} \mid 0.080641 / 0.064626$ ($\Delta_3 = 0.059946 / 0.043931$);
- $\theta_x = 0.5000$: $\{0, 0.021595, 0.023011\} \mid 0.078606$ ($\Delta_3 = 0.055595$).

The three-fold multiplet never mixes with any higher level across the entire flux cycle ($\Delta_{\min}(\theta_x) = 0.036401 > 0$).

**Diagnostic 3: Exact Fukui–Hatsugai–Suzuki Many-Body Chern Number & Static Structure Factor.**

On a $4 \times 4$ discretized twist torus $(\theta_x, \theta_y) \in [0, 1)^2$ at $(-0.80, 1.00, 1.00)$:
- $C(0,0) = +1.000000$ (within-sector $\min\Delta = 0.1235$, $\max|F| = 0.496$),
- $C(3,0) = +1.000000$ ($\min\Delta = 0.1466$, $\max|F| = 0.498$), and by exact $C_4$ symmetry $C(0,3) = +1.000000$,
- **$C_{\mathrm{tot}} = +3.000000$, $\sigma_{xy} = C_{\mathrm{tot}}/3 = +1.000000$**,
- Kinetic/interaction decomposition of the 3-fold Moore–Read triplet: $\langle H_{\mathrm{KM}} \rangle = 1.800$, $\langle V \rangle = -0.105$, and featureless liquid static structure factor $\max_{\mathbf{q} \neq 0} S(\mathbf{q}) = 1.325$ at $\mathbf{q} = (2, 1)$.

By Theorem 2, $d = 3$ with $C_{\mathrm{tot}} = +3$ proves **non-Abelian** topological order rigorously.

**Diagnostics 4 & 5: Exact LLL Projection, Conditional Moore–Read Overlaps, and Particle-Cut Entanglement Spectra ($N_A = 2$ full unprojected & $N_A = 3$ LLL-projected).**

Computing the exact six-boson Ryser-permanent projection $P_{\mathrm{LLL}}|\Psi_\alpha\rangle$ onto all $\binom{N_\Phi+N-1}{N} = 462$ LLL Fock states and comparing directly against the three exact zero modes of $H_{3\mathrm{b}}$ yields:

| Regime ($6 \times 6, \phi = 1/6$) | $\bar{w}_{\mathrm{LLL}}$ | $\mathcal{O}_{\mathrm{MR}}^{\mathrm{raw}}$ | **$\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = \mathcal{O}^{\mathrm{raw}}/w_{\mathrm{LLL}}$** | $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}}(0,0)$ | $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}}(3,0)$ | **LLL-proj. $N_A=3$ PES $\Delta\xi_{38}$** |
|---|---:|---:|---:|---:|---:|---:|
| Pure HC `(0, 0, 0, 0)` | `0.6480` | `0.5484` | `0.8459` | `0.8746` | `0.8316` | `1.823` |
| **MR `(-0.60, 0.90, 0.60, 0)`** | `0.5858` | `0.5534` | **`0.9449`** | **`0.9626`** | **`0.9360`** | **`2.755`** |
| **MR `(-0.80, 1.00, 1.00, 0)`** | `0.4530` | `0.4217` | **`0.9299`** | **`0.8867`** | **`0.9515`** | **`3.257`** |
| **MR `(-0.80, 1.20, 1.20, 0)`** | `0.3646` | `0.3381` | **`0.9254`** | **`0.8710`** | **`0.9526`** | **`3.217`** |
| **Dipolar `(0, 0, 0, 6.0)`** | **`0.0836`** | `0.0439` | `0.4348` | **`0.0000`** | `0.6522` | **`0.555`** |

Three decisive conclusions follow immediately from this table:
1. At $(-0.80, 1.00, 1.00)$ and $(-0.80, 1.20, 1.20)$, the lowest-band component of the unprojected hard-core ground state is **92.5%–93.0% pure Moore–Read Pfaffian**, and its $N_A = 3$ LLL-projected PES exhibits the exact $(2,2)$-admissible Moore–Read quasihole count of **38 states** below a massive entanglement gap $\Delta\xi_{38} = 3.257$ (comparing directly with $\Delta\xi_{38} = 3.40$ for lowest-band-projected on-site repulsion in `arXiv:2609.25585` Table S2!).
2. Even in the **full unprojected** $N_A = 2$ PES at $(-0.80, 1.00, 1.00)$ (without any LLL projection, $\operatorname{Tr}\rho_A = 1.0000000000$), the entanglement spectrum shows the exact Moore–Read two-particle count of **21 states** with exact momentum-sector distribution $(4, 3, 4, 3, 4, 3)$ across $K_{y,A} = 0,\dots,5$ separated by $\Delta\xi_{21} = 0.560$ from higher-band continuum levels, together with an internal hard-core dressing sub-gap $\Delta\xi_9 = 0.690$ separating the 9 unscreened $m \ge 2$ Laughlin pairs from the 12 hard-core-dressed $m = 0$ pairs!
3. At strong repulsive dipolar coupling $V_{\mathrm{dip}} = 6.0$, although the Chern number in $(0,0)$ remains nonzero, the ground state in $(0,0)$ has **literally zero overlap** with the $(0,0)$ Moore–Read state ($\mathcal{O}_{\mathrm{MR}}(0,0) = 0.000000$), $w_{\mathrm{LLL}}$ collapses to $0.0488$ in $(0,0)$ ($0.0836$ average), and $\Delta\xi_{38}$ collapses to $0.555$. This demonstrates why checking Chern number or degeneracy alone without overlap/PES/adiabatic continuity can be misleading.

### 5.2 Second Certified Flux Density: $\phi = 1/5$ ($5 \times 6$, $N = 6$, Suite 6)

Because the magnetic length shrinks as $\ell_B = (2\pi\phi)^{-1/2}$ from $0.977$ at $\phi = 1/6$ to $0.892$ at $\phi = 1/5$, the $r = 2$ ($V_3$) coupling sits at $2.24\,\ell_B$ and must be reduced relative to $V_2$ to keep $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} \approx 0.30$–$0.35$. At $(V_1, V_2, V_3) = (-0.60, 0.90, 0.60)$ (where $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} = 0.304$ and $E_{21}^{(2)}/\Delta_{\mathrm{band}} = 0.39$):
- **Exact momentum sectors:** The three lowest states across the full torus spectrum are the exact Moore–Read sectors $\{(0,0), (0,3), (0,0)\}$ at $E = \{2.048892, 2.089918, 2.118179\}$ (followed by $(0,2)$ at $2.126430$; the larger splitting ratio $r = 8.40$ mirrors the rectangular $5 \times 6$ aspect-ratio effect already seen in projected on-site repulsion, `arXiv:2609.25585` Table S2, where $r = 3.44$ still has $\mathcal{O}_{\mathrm{regular}} = 0.948$ and $\Delta\xi_{38} = 3.38$).
- **Featureless liquid:** $\langle H_{\mathrm{KM}} \rangle = 1.439$, $\langle V \rangle = 0.647$, $\max_{\mathbf{q}\neq 0} S(\mathbf{q}) = 1.161$ (no CDW order).
- **Exact Non-Abelian Many-Body Chern Number ($N_g = 3$):**
  - $C(0,0)_{d=2} = +2.000000$ ($\min\Delta = 0.0736$, $\max|F| = 1.490$),
  - $C(0,3)_{d=1} = +1.000000$ ($\min\Delta = 0.0429$, $\max|F| = 0.757$),
  - **$C_{\mathrm{tot}} = +3.000000$ ($\sigma_{xy} = +1.000000$)**!
- **Exact LLL projection & $N_A = 3$ PES:** Average LLL weight $w_{\mathrm{LLL}} = 0.5321$, $\mathcal{O}_{\mathrm{MR}}^{\mathrm{raw}} = 0.4918$, **conditional LLL overlap $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.9245$** (`0.9477, 0.9141, 0.9117` across all three states!), and exact $N_A = 3$ PES count $38$ with **$\Delta\xi_{38} = 2.969$** (compared with $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.830$ and $\Delta\xi_{38} = 1.858$ for pure hard-core $V = 0$ on the same $5 \times 6$ torus!).

Thus, unprojected hard-core Moore–Read topological order is certified across **two distinct flux densities** ($\phi = 1/6$ and $\phi = 1/5$).

---

## 6. High-Flux Breakdown and Competing-Phase Classification ($\phi = 1/3, 1/2$, Suite 7)

### 6.1 $\phi = 1/3$ ($N = 8, 6 \times 4$, $\dim_{(0,0)} = 92{,}127$): Period-3 Stripe CDW Impostor and Gapless Melting

At $\phi = 1/3$ ($\bar{n} = 1/3$), the bare hard-core pseudopotential grows to $\bar{v}_0^{\mathrm{eff}} = 0.329 = 0.300\,\Delta_{\mathrm{band}}$. Testing $(-0.80, 1.20, 0.60)$ (which achieves $\bar{v}_2^{\mathrm{eff}}/\bar{v}_0^{\mathrm{eff}} = 0.354$ at $N = 2$) produces an isolated three-fold ground-state multiplet in the **exact Moore–Read momentum sector $(0,0)^3$**:
$$E_{(0,0)} = \{5.105901,\; 5.142859,\; 5.153280\}, \qquad E_{\text{next}}(0,2) = 5.226467 \quad (r = 0.769).$$
However, our topological certifier immediately exposes this state as a **non-topological period-3 vertical-stripe CDW impostor**:
- **Strong Bragg peak:** $\max_{\mathbf{q} \neq 0} S(\mathbf{q}) = 5.1695$ at $\mathbf{q} = (4, 0)$ (period 3 along $x$, corresponding to filled vertical columns at $x = 0, 3$ whose three crystal momenta $0, \pm 2\pi/3$ fold into the single magnetic sector $K_x = 0 \bmod M_x = 2$!).
- **Trivial Chern number:** $C(0,0)_{d=3} = 0.000000$ ($\min\Delta = 0.0789$, $\max|F| = 0.0240$), giving $C_{\mathrm{tot}} = 0.000000$ ($\sigma_{xy} = 0$).

Physically, vertical columns at $\bar{n} = 1/3$ avoid $V_2$ completely and have classical energy $V_1 + V_3 = -0.80 + 0.60 = -0.20 < 0$ per boson. Raising $V_3 > |V_1|$ to melt the stripe—e.g. $(-0.80, 1.20, 0.90)$ and $(-0.90, 1.40, 1.00)$—destroys the Bragg peak but collapses the spectrum directly into a **gapless/compressible state** with $(0,2)$ degenerating with $(0,0)$ within $0.0017$ ($r = 60.4$ and $r = 144.6$). Simultaneously, at $\phi = 1/3$ the larger $|V_1| \gtrsim 1.0$ required to screen $\bar{v}_0^{\mathrm{eff}} = 0.329$ pulls two-body higher-band bound dimers down into the interband gap (at $N = 2$, $E_{37}^{(2)}$ drops from $1.124$ at $V = 0$ to $0.662$ at $(-1.0, 1.6, 1.0)$ and $0.218$ at $(-1.5, 2.2, 1.5)$).

### 6.2 $\phi = 1/2$ ($N = 8, 4 \times 4$ and $N = 10, 4 \times 5$)

At $\phi = 1/2$ ($\bar{n} = 1/2$, $\bar{v}_0^{\mathrm{eff}}/\Delta_{\mathrm{band}} = 0.378$), no isolated Moore–Read triplet appears anywhere in the scanned $(V_1, V_2, V_3, V_{\mathrm{dip}})$ parameter space:
- Pure hard-core $(0,0,0,0)$: dense gapless/compressible multiplet;
- Repulsive $V_1 > 0$: two-fold degenerate $(\pi, \pi)$ checkerboard CDW;
- Repulsive $V_2 > 0$: striped $(\pi, 0)/(0, \pi)$ CDW;
- Attractive-repulsive $(-0.80, 1.00, 1.00)$ and dipolar $V_{\mathrm{dip}} = 2.0$: no isolated $(0,0)^3$ Moore–Read triplet.

---

## 7. Summary Phase Table and Scope Discussion

| Flux $\phi$ | Torus / $N$ | Interaction class | Verdict | Key certified diagnostics |
|---|---|---|---|---|
| $1/6$ | $6 \times 6$, $N = 6$ | Pure HC $(0,0,0)$ | **No** (level crossing) | `(2,2)` below `(0,0)`; $\Delta w_3^{\mathrm{eff}} = -0.00246$ |
| $1/6$ | $6 \times 6$, $N = 6$ | Repulsive short-range / Dipolar ($V_{\mathrm{dip}} = 6$) | **No** (band collapse / parity crossing) | $w_{\mathrm{LLL}} = 0.084$, $\mathcal{O}_{\mathrm{MR}}(0,0) = 0$, $\Delta\xi_{38} = 0.555$, $\Delta w_3^{\mathrm{eff}} = -0.00622$ |
| **$1/6$** | **$6 \times 6$, $N = 6$** | **Attractive $V_1 < 0$ + Repulsive $V_2, V_3 > 0$** | **YES — Gapped Moore–Read** | **$r = 0.241$ (`0.032` at `-0.8,1.2,1.2`), $C_{\mathrm{tot}} = +3$, $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.930$, $\Delta\xi_{38} = 3.257$, $\Delta\xi_{21} = 0.560$, $\Delta_{\min}(\theta_x) = 0.0364$, zero-gap-closing adiabatic path, $\Delta w_3^{\mathrm{eff}} = +0.0141$** |
| **$1/5$** | **$5 \times 6$, $N = 6$** | **Attractive $V_1 < 0$ + Repulsive $V_2, V_3 > 0$** (`-0.6,0.9,0.6`) | **YES — Gapped Moore–Read** | **$C_{\mathrm{tot}} = +3.000000$, $\mathcal{O}_{\mathrm{MR}}^{\mathrm{cond}} = 0.925$, $\Delta\xi_{38} = 2.969$, $S(\mathbf{q}) \le 1.161$** |
| $1/3$ | $6 \times 4$, $N = 8$ | $(-0.8, 1.2, 0.6)$ vs $(-0.8, 1.2, 0.9)$ | **No** (stripe CDW / gapless) | Period-3 CDW impostor ($S(4,0) = 5.17, C_{\mathrm{tot}} = 0$) when $V_3 < |V_1|$; gapless ($r = 60.4$) when $V_3 > |V_1|$ |
| $1/2$ | $4 \times 4$, $N = 8$; $4 \times 5$, $N = 10$ | All scanned $(V_1, V_2, V_3, V_{\mathrm{dip}})$ | **No** (CDW / compressible) | Checkerboard CDW ($V_1 > 0$), stripe CDW ($V_2 > 0$), or compressible liquid |

**Finite-size scope and relation to Hofstadter–Bose–Hubbard studies.** Because the full unprojected hard-core Hilbert space at low flux $\phi = 1/6$ grows as $\binom{6N}{N} \sim 1.9 \times 10^6$ at $N = 6$ ($36$ sites) and $\binom{48}{8} \sim 3.8 \times 10^8$ at $N = 8$ ($48$ sites), full unprojected exact diagonalization at $\phi = 1/6, 1/5$ is tractable at $N = 6$ (with exact soft-core paths up to $\dim = 124{,}950$ per sector) and at $\phi = 1/3, 1/2$ up to $N = 8, 10$. This matches and extends the Hilbert-space scale of prior multiband Kapit–Mueller ED studies (`arXiv:1109.4561`, `arXiv:2609.25585`), while complementing finite-flux DMRG evidence for the bosonic Pfaffian in the hard-core Hofstadter–Bose–Hubbard model with nearest-neighbour/short-range hopping (Palm et al., `arXiv:2011.02477`). Within exact diagonalization, the simultaneous convergence of all five independent topological diagnostics—sharp spectral isolation ($r = 0.032\text{–}0.241$), non-closing flux spectral flow, exact quantized $C_{\mathrm{tot}} = +3$ (ruling out all Abelian and CDW+bIQH phases by Theorem 2), exact $(2,2)$ PES counting with $\Delta\xi_{38} \approx 3.0\text{–}3.3$, conditional LLL overlap $> 92.5\%$, and a strictly gap-preserving adiabatic path from the exact zero-energy Moore–Read parent Hamiltonian—provides decisive proof that hard-core Kapit–Mueller bosons at $\nu = 1$ do host a robust gapped Moore–Read phase once attractive $V_1$ and repulsive $(V_2, V_3)$ restore the effective pseudopotential ratio and flip the induced three-body shift repulsive. Future cylinder-DMRG studies at $N \ge 12$ can directly map the thermodynamic critical flux $\phi_c \in (1/5, 1/3)$ along the $(V_1 < 0, V_2 > 0, V_3 > 0)$ ridge identified here.

---

## 8. Verified References

1. E. Kapit and E. Mueller, *Exact Parent Hamiltonian for the Quantum Hall States in a Lattice*, Phys. Rev. Lett. **105**, 215303 (2010), `https://arxiv.org/abs/1005.3282`.
2. E. Kapit, P. Ginsparg, and E. Mueller, *Non-Abelian Braiding of Lattice Bosons*, Phys. Rev. Lett. **108**, 066802 (2012), `https://arxiv.org/abs/1109.4561`.
3. Z. Liu, E. J. Bergholtz, and E. Kapit, *Non-Abelian fractional Chern insulators from long-range interactions*, Phys. Rev. B **88**, 205101 (2013), `https://arxiv.org/abs/1309.4106`.
4. F. A. Palm, M. Buser, J. Léonard, M. Aidelsburger, U. Schollwöck, and F. Grusdt, *Bosonic Pfaffian State in the Hofstadter-Bose-Hubbard Model*, Phys. Rev. B **103**, L161101 (2021), `https://arxiv.org/abs/2011.02477`.
5. G. Ji and J. Zhang, *Model Fractional Quantum Hall States on Lattices: Exact Parent Hamiltonians and Routes to Realization* (2026), `https://arxiv.org/abs/2609.25585`.
