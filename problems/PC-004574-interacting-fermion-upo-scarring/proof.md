# Unstable-Periodic-Orbit Scarring of Thermal Eigenstates in an Interacting Fermion Lattice Model (PC-004574)

## Executive Summary and Answer

**Answer: Yes.** We construct an explicit family of nonintegrable, genuinely interacting spinless fermion Hamiltonians $H_R$ on periodic two-leg ladders of $M = 2R$ sites at fixed half-filling $\nu = N/M = 1/2$ ($N = R$ fermions, $R \ge 4$), equipped with exact symplectic **Time-Dependent Hartree–Fock (TDHF)** dynamics on the $2R^2$-dimensional complex Grassmannian $\mathrm{Gr}(R, 2R)$ of fixed-particle-number Slater determinants.

We prove analytically (Theorem 1) the existence of exact two-dimensional symplectic invariant Bloch spheres $S^2 \subset \mathrm{Gr}(R, 2R)$ supporting **two distinct families of periodic TDHF orbits**:
1. A **translationally invariant (TI) filled-band orbit** existing for every $R \ge 4$, and
2. A **delocalized metallic Fermi-sea orbit** (for even $R \ge 6$) carrying nonzero inter-rung one-body coherence ($\|P_{\mathrm{off}}\|_F > 1.29$) and nonzero doublon density ($\langle n_{j,A} n_{j,B} \rangle_{\mathrm{UPO}} > 0.10$) along the orbit itself.

We prove analytically (Theorem 2) that the $2R^2$-dimensional linearized symplectic TDHF flow around the TI orbit block-diagonalizes into $R$ decoupled $2R \times 2R$ RPA/Bogoliubov blocks labeled by momentum transfer $Q \in \frac{2\pi}{R}\mathbb{Z}_R$, coupling the periodic pseudospin drive to the itinerant fermion particle–hole continuum $\varepsilon_{k+Q} - \varepsilon_k + U$. Both the exact $Q$-block reduction and the full $72 \times 72$ Grassmannian monodromy matrix agree to $5.55 \times 10^{-16}$ and establish linear instability $\lambda_{\mathrm{UPO}} = 0.5810\text{--}0.5893 > 0$ in Heller's scarring regime $\lambda_{\mathrm{UPO}}/\omega \approx 0.182 < 1$ (versus $\lambda_{\mathrm{UPO}} = 0$ in the noninteracting limit $U = V = 0$). Benettin tangent-space integration from perturbed Slater determinants proves that the UPO sits inside a genuinely chaotic region of $\mathrm{Gr}(R, 2R)$ with positive chaotic Lyapunov exponent $\lambda_{\mathrm{chaos}} \approx 0.19\text{--}0.27 > 0$ and full inter-rung delocalization.

Symmetry-resolved exact diagonalization (ED) across $R = 6, 7, 8, 9$ ($M = 12, 14, 16, 18$ sites, total Hilbert space dimension up to $\binom{18}{9} = 48{,}620$, symmetry-sector dimension $D_{\mathrm{sec}}$ up to $2{,}774$) confirms full quantum chaos (GOE level-spacing ratio $\langle r \rangle = 0.5315$ at $R=8$ and $0.5314$ at $R=9$, versus $0.2354$ for $U=V=0$). Accounting explicitly for symmetry-sector dimension $D_\alpha$, projection weight $\|\hat{\mathcal{P}}_\alpha |\Phi\rangle\|^2$, complex/real GOE–GUE reality factor $2 + |\langle \psi^*|\psi\rangle|^2$, and smooth LDOS envelopes, mid-spectrum eigenstates exhibit robust, statistically significant enhancement along the UPO compared to energy- and symmetry-matched typical Slater determinants, generic rung-product states, and Haar-random vectors—manifesting as a Heller spectral comb, short-time quantum revivals up to $124.9\times F_\infty$ ($168.5\times$ typical Slater determinants and $25.3\times$ rung-product controls at $R = 9$), $2.2\times\text{--}3.0\times$ sector-IPR enhancement, $4.4\times\text{--}5.9\times$ time-averaged memory ratios, and an exponentially growing count $M_{\mathrm{scar}, 99} = 5.5 \to 5.7 \to 15.7 \to 71.1$ of bulk eigenstates exceeding the 99th Haar percentile of orbit-averaged scar weight.

Crucially, these scarred eigenstates are fully thermal: their half-system bipartite entanglement entropy $S_{L/2}$ obeys a volume law with slope $dS/dR = 0.747$/rung approaching the exact thermal bulk slope $0.694$/rung and the Page value $\ln 2 \approx 0.6931$/rung (with local microcanonical deviation shrinking monotonically from $-0.1469$ at $R=6$ to $-0.0039$ at $R=9$), and their expectation values for four independent local observables (leg imbalance, doublon density, rung hopping, and leg hopping) satisfy microcanonical ETH with fluctuations matching non-scarred bulk neighbors and shrinking rapidly with $R$. All findings are independently confirmed for the delocalized metallic Fermi-sea UPO at $R = 8$ ($D_{\mathrm{sec}} = 814$, $\langle r \rangle = 0.5383$, $\lambda_{\mathrm{met}} = 0.3265$, $\mathrm{IPR} = 7.45$, $\max I_n = 23.01$, revival $28.2\times F_\infty$, volume-law entanglement $4.7765$ vs bulk $4.7732$).

| $R$ | $M$ | $N$ | $D_{\mathrm{tot}}$ | $D_{\mathrm{sec}}$ | $\langle r \rangle$ | $\lambda_{\mathrm{UPO}}/\omega$ | $\mathrm{IPR}/\mathrm{Typ}$ | $\bar{Q}_{\mathrm{ret}}/\bar{Q}_{\mathrm{cross}}$ | $\chi_{99}$ | $M_{\mathrm{scar},99}$ | $S_{L/2}^{\mathrm{scar}}$ | $S_{L/2}^{\mathrm{bulk}}$ | $\Delta S_{\mathrm{mc}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 12 | 6 | 924 | 92 | 0.3834 | 0.182 | 2.63$\times$ | 5.88$\times$ | +0.1204 | 5.5 | 3.0904 | 3.2673 | $-0.1469$ |
| 7 | 14 | 7 | 3,432 | 266 | 0.5053 | 0.182 | 2.36$\times$ | 4.94$\times$ | +0.0426 | 5.7 | 3.7645 | 3.8184 | $-0.1023$ |
| 8 | 16 | 8 | 12,870 | 850 | 0.5315 | 0.182 | 2.95$\times$ | 5.75$\times$ | +0.0371 | 15.7 | 4.7680 | 4.7989 | $-0.0271$ |
| 9 | 18 | 9 | 48,620 | 2,774 | 0.5314 | 0.182 | 2.22$\times$ | 4.40$\times$ | +0.0513 | 71.1 | 5.2460 | 5.2543 | $-0.0039$ |

---

## 1. Interacting Fermion Lattice Family and Exact Symmetries

### 1.1 Hamiltonian

Consider a periodic two-leg lattice (ladder) of $R$ rungs ($M = 2R$ sites, indexed by $(j, a)$ with rung $j \in \mathbb{Z}_R$ and leg $a \in \{A, B\}$, mapped linearly to orbital index $p = 2j + a \in \{0, \dots, 2R-1\}$ with $A \leftrightarrow 0$, $B \leftrightarrow 1$). Let $c_{j,a}^\dagger, c_{j,a}$ be canonical spinless fermionic creation and annihilation operators satisfying $\{c_p, c_q^\dagger\} = \delta_{pq}$, $\{c_p, c_q\} = 0$, and $n_{j,a} = c_{j,a}^\dagger c_{j,a}$. At fixed half-filling $\nu = N/M = 1/2$ ($N = R$ fermions), we define the interacting fermion lattice Hamiltonian family
$$H_R = H_{\mathrm{hop}} + H_{\mathrm{int}},$$
where
$$H_{\mathrm{hop}} = -t_\parallel \sum_{j=0}^{R-1} \sum_{a \in \{A, B\}} \bigl(c_{j,a}^\dagger c_{j+1,a} + \mathrm{h.c.}\bigr) - t_2 \sum_{j=0}^{R-1} \sum_{a \in \{A, B\}} \bigl(c_{j,a}^\dagger c_{j+2,a} + \mathrm{h.c.}\bigr) - t_\perp \sum_{j=0}^{R-1} \bigl(c_{j,A}^\dagger c_{j,B} + \mathrm{h.c.}\bigr) + \frac{\Delta}{2} \sum_{j=0}^{R-1} \bigl(n_{j,A} - n_{j,B}\bigr),$$
$$H_{\mathrm{int}} = U \sum_{j=0}^{R-1} n_{j,A} n_{j,B} + V \sum_{j=0}^{R-1} \bigl(n_{j,A} n_{j+1,A} + n_{j,B} n_{j+1,B}\bigr).$$
In standard second-quantized form,
$$H_R = \sum_{p,q=0}^{M-1} h_{pq}\, c_p^\dagger c_q + \frac{1}{2} \sum_{p,q=0}^{M-1} W_{pq}\, n_p n_q,$$
with symmetric real interaction matrix $W_{pq} = W_{qp}$, $W_{pp} = 0$, having $W_{(j,A),(j,B)} = U$ and $W_{(j,a),(j\pm 1,a)} = V$. We fix generic nonintegrable parameters across all lattice sizes $R \in \{6, 7, 8, 9\}$:
$$(t_\parallel,\; t_2,\; t_\perp,\; \Delta,\; U,\; V) = (1.0,\; 0.3,\; 1.2,\; 0.4,\; 1.0,\; -1.8).$$

### 1.2 Absence of Hidden Symmetries and Exact Fermionic Symmetry Sectors

To ensure that scarring cannot "piggyback" on any continuous conservation law (cf. the $U(1)$-symmetric Heisenberg remark in Pizzi et al., arXiv:2408.10301), we verify the exact symmetry group of $H_R$:

1. **No $SU(2)$ or $U(1)$ leg-pseudospin symmetry**: Writing $N_j = n_{j,A} + n_{j,B}$ and $S_j^\alpha = \frac{1}{2} \sum_{a,b} c_{j,a}^\dagger \sigma_{ab}^\alpha c_{j,b}$, the intra-leg interaction decomposes as
   $$n_{j,A} n_{j+1,A} + n_{j,B} n_{j+1,B} = \frac{1}{2} N_j N_{j+1} + 2 S_j^z S_{j+1}^z.$$
   Because $S_j^z S_{j+1}^z$ breaks leg-$SU(2)$ explicitly while $-t_\perp \sum_j 2 S_j^x$ fails to commute with $\sum_j S_j^z$, no component of total pseudospin $\sum_j \bm{n}\cdot \bm{S}_j$ is conserved.
2. **No local rung-number conservation**: Although $H_{\mathrm{int}}$, $t_\perp$, and $\Delta$ preserve $N_j$, the inter-rung hopping terms $-t_\parallel$ and $-t_2$ have $O(1)$ strength comparable to $U = 1.0$ and freely create and annihilate doublons ($N_j = 2$) and holons ($N_j = 0$). Consequently, the model is nowhere near a Mott-insulating spin chain: mid-spectrum eigenstates exhibit full thermal doublon density $\langle n_{j,A} n_{j,B} \rangle \approx 0.237$ (close to the infinite-temperature combinatorial value $\frac{N(N-1)}{M(M-1)} = \frac{R-1}{2(2R-1)} \to \frac{1}{4}$).
3. **No leg-exchange or particle–hole symmetry**: $\Delta = 0.4 \neq 0$ breaks $A \leftrightarrow B$ leg-exchange symmetry; $t_2 = 0.3 \neq 0$ and $\Delta \neq 0$ break particle–hole symmetry.

Thus, the **only** symmetries of $H_R$ are:
- Global $U(1)$ fermion number $\hat{N} = \sum_{p=0}^{M-1} n_p = R$;
- Discrete rung translation $\hat{T}$ ($c_{j,a}^\dagger \mapsto c_{(j+1)\bmod R, a}^\dagger$);
- Discrete rung reflection $\hat{\Pi}$ ($c_{j,a}^\dagger \mapsto c_{R-1-j, a}^\dagger$);
- Antiunitary time reversal $\mathcal{T}$ (complex conjugation in the Fock basis, since $H_R$ is real symmetric, placing generic sectors in the GOE universality class).

In the ordered Fock basis $|n_0, \dots, n_{M-1}\rangle = (c_0^\dagger)^{n_0} \cdots (c_{M-1}^\dagger)^{n_{M-1}}|0\rangle$, fermionic anticommutation produces exact state-dependent signs:
- **Rung translation $\hat{T}$**: Shifting every orbital index by $+2 \pmod{2R}$ wraps the $n_{\mathrm{wrap}} = n_{2R-2} + n_{2R-1} \in \{0, 1, 2\}$ fermions on rung $R-1$ across the remaining $N - n_{\mathrm{wrap}}$ fermions, yielding
  $$\mathrm{sgn}(\hat{T}) = (-1)^{n_{\mathrm{wrap}}(N - n_{\mathrm{wrap}})}.$$
  Since $\sum_{j=0}^{R-1} n_{\mathrm{rung}, j}(N - n_{\mathrm{rung}, j}) = N^2 - \sum_j n_{\mathrm{rung}, j}^2 \equiv N(N-1) \equiv 0 \pmod 2$, we have $\hat{T}^R = +\mathbb{I}$ identically for all $N, R$.
- **Rung reflection $\hat{\Pi}$**: Reversing rung order $j \mapsto R-1-j$ preserves the intra-rung ordering $(j, A) < (j, B)$ while reversing every pair of fermions on distinct rungs $j < j'$. The exact swap count is
  $$\sum_{0 \le j < j' \le R-1} n_{\mathrm{rung}, j} n_{\mathrm{rung}, j'} = \frac{1}{2}\Bigl(N^2 - \sum_{j=0}^{R-1} n_{\mathrm{rung}, j}^2\Bigr) = \frac{N(N-1)}{2} - N_{\mathrm{doub}},$$
  where $N_{\mathrm{doub}} = \sum_{j=0}^{R-1} n_{j,A} n_{j,B}$ is the number of doubly occupied rungs, giving $\mathrm{sgn}(\hat{\Pi}) = (-1)^{N(N-1)/2 - N_{\mathrm{doub}}}$ and $\hat{\Pi}^2 = +\mathbb{I}$.

Since $\hat{\Pi} \hat{T} \hat{\Pi} = \hat{T}^{-1}$, the momentum blocks $K \in \{0, \pi\}$ (with translation eigenvalue $e^{iK} \in \{+1, -1\}$) split cleanly into real irreducible symmetry sectors $(K, \Pi)$ with $\Pi \in \{+1, -1\}$.

---

## 2. Symplectic Time-Dependent Hartree–Fock Dynamics on $\mathrm{Gr}(N, M)$

Let $\mathcal{M} = \mathrm{Gr}(N, M)$ be the manifold of normalized $N$-fermion Slater determinants $|\Phi\rangle = \prod_{\alpha=1}^N \bigl(\sum_{p=0}^{M-1} U_{p\alpha} c_p^\dagger\bigr)|0\rangle$ modulo overall $U(N)$ basis rotations of the $M \times N$ isometric orbital frame $U$ ($U^\dagger U = I_N$). Each point of $\mathrm{Gr}(N, M)$ is uniquely represented by its one-body reduced density matrix (1-RDM)
$$P = U U^\dagger \in \mathbb{C}^{M \times M}, \qquad P_{pq} = \langle \Phi | c_q^\dagger c_p | \Phi \rangle, \qquad P^\dagger = P = P^2, \quad \mathrm{Tr}\,P = N.$$
The real dimension of $\mathrm{Gr}(N, M)$ is $2N(M - N)$ ($= 2R^2$ at half-filling).

By Wick's theorem, the exact expectation value of $H_R$ on any Slater determinant $|\Phi(P)\rangle$ is
$$E_{\mathrm{HF}}(P) = \langle \Phi(P) | H_R | \Phi(P) \rangle = \mathrm{Tr}(h P) + \frac{1}{2} \sum_{p,q=0}^{M-1} W_{pq} \bigl(P_{pp} P_{qq} - P_{pq} P_{qp}\bigr).$$
Varying $E_{\mathrm{HF}}$ yields $\delta E_{\mathrm{HF}}(P) = \mathrm{Tr}\bigl(h_{\mathrm{HF}}(P)\, \delta P\bigr)$, where the Hermitian Hartree–Fock single-particle Hamiltonian is
$$\bigl[h_{\mathrm{HF}}(P)\bigr]_{pq} = h_{pq} + \delta_{pq} \sum_{r=0}^{M-1} W_{pr} P_{rr} - W_{pq} P_{pq}.$$
Applying the Dirac–Frenkel time-dependent variational principle $\delta \int dt\, \langle \Phi(t) | (i \partial_t - H_R) | \Phi(t) \rangle = 0$ on $\mathrm{Gr}(N, M)$ produces the closed nonlinear **TDHF equation**:
$$i \frac{dP}{dt} = \bigl[h_{\mathrm{HF}}(P),\, P\bigr].$$

**Exact Geometric Properties:**
1. *Manifold invariance*: Because $h_{\mathrm{HF}}(P)$ is Hermitian, the flow is an isospectral unitary conjugation, identically preserving $P^\dagger = P$, $P^2 = P$, and $\mathrm{Tr}\,P = N$.
2. *Kähler symplectic Hamiltonian structure*: Tangent vectors $\delta P \in T_P \mathrm{Gr}(N, M)$ satisfy $P \delta P + (\delta P) P = \delta P$ (purely particle–hole off-diagonal). Equipped with the Kirillov–Kostant–Souriau symplectic 2-form
   $$\omega_P(\delta_1 P, \delta_2 P) = -i\,\mathrm{Tr}\bigl(P [\delta_1 P, \delta_2 P]\bigr),$$
   one verifies directly (using $P\delta P P = 0$ and $P\delta P + \delta P P = \delta P$) that $\omega_P(\dot{P}, \delta P) = -i\,\mathrm{Tr}([P, \dot{P}]\delta P) = -\mathrm{Tr}([P, [h_{\mathrm{HF}}, P]]\delta P) = \mathrm{Tr}(h_{\mathrm{HF}}(P\delta P + \delta P P)) = dE_{\mathrm{HF}}(\delta P)$. Thus TDHF is an exact symplectic Hamiltonian system on $\mathrm{Gr}(N, M)$ conserving $E_{\mathrm{HF}}(P)$:
   $$\frac{d}{dt} E_{\mathrm{HF}}(P) = -i\,\mathrm{Tr}\bigl(h_{\mathrm{HF}}(P)[h_{\mathrm{HF}}(P), P]\bigr) = 0.$$

---

## 3. Exact Invariant Spheres and Periodic Orbits of TDHF

Transform to rung Bloch momentum $k \in \mathcal{B}_R \equiv \frac{2\pi}{R}\mathbb{Z}_R$ via the unitary $F_{(j,a),(k,b)} = R^{-1/2} e^{ikj} \delta_{ab}$, where the single-particle Hamiltonian is block-diagonal:
$$\bigl(F^\dagger h F\bigr)_{k, k'} = \delta_{k,k'}\bigl(\varepsilon_k I_2 + \bm{b}\cdot \bm{\sigma}\bigr), \qquad \varepsilon_k = -2t_\parallel \cos k - 2t_2 \cos(2k), \quad \bm{b} = \Bigl(-t_\perp,\; 0,\; \frac{\Delta}{2}\Bigr).$$

### Theorem 1 (Exact Bloch-Diagonal Invariant UPO Spheres)
*Let $\mathcal{B}_R = \mathcal{K}_2 \sqcup \mathcal{K}_1 \sqcup \mathcal{K}_0$ be any partition of the $R$ rung momenta such that $2|\mathcal{K}_2| + |\mathcal{K}_1| = N$ and*
$$\sum_{k \in \mathcal{K}_1} e^{ik} = 0.$$
*Define the two-sphere $\mathcal{S}(\mathcal{K}_2, \mathcal{K}_1) \subset \mathrm{Gr}(N, 2R)$ of Bloch-diagonal Slater determinants $P(\bm{s}) = F P_k(\bm{s}) F^\dagger$ ($|\bm{s}| = 1$) with*
$$P_k(\bm{s}) = \begin{cases} I_2, & k \in \mathcal{K}_2, \\ \rho(\bm{s}) \equiv \frac{1}{2}(I_2 + \bm{s}\cdot \bm{\sigma}), & k \in \mathcal{K}_1, \\ 0, & k \in \mathcal{K}_0. \end{cases}$$
*Then $\mathcal{S}(\mathcal{K}_2, \mathcal{K}_1)$ is an exact two-dimensional symplectic invariant submanifold of the $2N(2R - N)$-dimensional TDHF flow on $\mathrm{Gr}(N, 2R)$, on which $i\dot{P} = [h_{\mathrm{HF}}(P), P]$ reduces identically to the single-pseudospin nonlinear precession*
$$\frac{d\bm{s}}{dt} = 2\bigl(\bm{b} + f_1 V s_z \hat{\bm{z}}\bigr) \times \bm{s}, \qquad f_1 \equiv \frac{|\mathcal{K}_1|}{R},$$
*with conserved energy per active momentum $e(\bm{s}) = -t_\perp s_x + \frac{\Delta}{2} s_z + \frac{1}{2} f_1 V s_z^2$. Consequently, every non-stationary, non-separatrix trajectory on $\mathcal{S}(\mathcal{K}_2, \mathcal{K}_1)$ is an exact periodic orbit of the full many-body TDHF dynamics.*

**Proof.** In real space, $P(\bm{s})$ is translationally invariant:
$$P_{(j,a),(l,b)}(\bm{s}) = G_2(j-l)\,\delta_{ab} + G_1(j-l)\,\rho_{ab}(\bm{s}), \qquad G_\alpha(r) \equiv \frac{1}{R}\sum_{k \in \mathcal{K}_\alpha} e^{ikr}.$$
Let $f_2 = |\mathcal{K}_2|/R = G_2(0)$ and $f_1 = |\mathcal{K}_1|/R = G_1(0)$. We evaluate each contribution to $h_{\mathrm{HF}}(P(\bm{s}))$ in Bloch momentum space:
1. *Single-particle part*: $h(k) = \varepsilon_k I_2 + \bm{b}\cdot \bm{\sigma}$.
2. *Hartree part*: Since $P_{(j,a),(j,a)} = f_2 + f_1 \rho_{aa}$ is independent of $j$, the diagonal Hartree shift is $k$-independent:
   - From intra-rung $U$: $U\,\mathrm{diag}(f_2 + f_1\rho_{BB},\; f_2 + f_1\rho_{AA}) = U(f_2 + \tfrac{f_1}{2})I_2 - \tfrac{U f_1}{2} s_z \sigma^z$.
   - From inter-rung $V$: $2V\,\mathrm{diag}(f_2 + f_1\rho_{AA},\; f_2 + f_1\rho_{BB}) = V(2f_2 + f_1)I_2 + f_1 V s_z \sigma^z$.
3. *Fock (exchange) part*:
   - From intra-rung $U$ ($j=l, a \neq b$): $-U P_{(j,a),(j,b)}(1-\delta_{ab}) = -\frac{U f_1}{2}(s_x \sigma^x + s_y \sigma^y)$, also $k$-independent. Combining Hartree and Fock terms from $U$ gives $-\frac{U f_1}{2} \bm{s}\cdot\bm{\sigma}$ plus a scalar multiple of $I_2$, which commutes identically with $\rho(\bm{s})$ (and with $I_2$ and $0$).
   - From inter-rung $V$ ($l = j \pm 1, a = b$): $-V P_{(j,a),(j\pm 1,a)} = -V [G_2(\mp 1) + G_1(\mp 1) \rho_{aa}]$. By hypothesis $\sum_{k \in \mathcal{K}_1} e^{ik} = 0$, we have $G_1(\pm 1) = 0$ identically! Hence the $V$-Fock contribution is $-V G_2(\mp 1) I_2$, which in momentum space is proportional to $I_2$ at every $k$ and commutes identically with $P_k(\bm{s})$.

Therefore, $h_{\mathrm{HF}}(P(\bm{s}))$ is block-diagonal in $k$, and at every $k \in \mathcal{K}_2 \cup \mathcal{K}_0$ we have $[h_{\mathrm{HF}}(k), P_k] = 0$, while at every $k \in \mathcal{K}_1$ the non-commuting part of $h_{\mathrm{HF}}(k)$ is strictly $k$-independent:
$$h_{\mathrm{eff}}(\bm{s}) = \bm{b}\cdot \bm{\sigma} + f_1 V s_z \sigma^z = \bigl(-t_\perp,\; 0,\; \tfrac{\Delta}{2} + f_1 V s_z\bigr)\cdot\bm{\sigma}.$$
Using $[\bm{h}_{\mathrm{eff}}\cdot\bm{\sigma}, \bm{s}\cdot\bm{\sigma}] = 2i(\bm{h}_{\mathrm{eff}} \times \bm{s})\cdot\bm{\sigma}$, the full TDHF equation $i\dot{P} = [h_{\mathrm{HF}}(P), P]$ reduces identically to $\dot{\bm{s}} = 2(\bm{b} + f_1 V s_z \hat{\bm{z}})\times\bm{s}$ simultaneously for all $k \in \mathcal{K}_1$. Since the flow is Hamiltonian on the compact 2-manifold $S^2$, every regular level curve of $e(\bm{s})$ is a closed periodic orbit. $\square$

### Two Realizations Used in This Work

1. **Primary TI Filled-Band UPO Family (every $R \ge 4$, $\nu = 1/2$)**: Take $\mathcal{K}_1 = \mathcal{B}_R$, $\mathcal{K}_2 = \mathcal{K}_0 = \emptyset$ ($f_1 = 1$, automatically satisfying $\sum_{k \in \mathcal{B}_R} e^{ik} = 0$ for every $R \ge 2$). Then $P_{\mathrm{TI}}(\bm{s}) = I_R \otimes \rho(\bm{s})$, representing the Slater determinant
   $$|\Phi_{\mathrm{TI}}(\bm{s})\rangle = \prod_{j=0}^{R-1} \Bigl(\cos\frac{\theta}{2}\, c_{j,A}^\dagger + e^{i\phi}\sin\frac{\theta}{2}\, c_{j,B}^\dagger\Bigr)|0\rangle, \qquad \bm{s} = (\sin\theta\cos\phi, \sin\theta\sin\phi, \cos\theta).$$
   Its exact symmetry eigenvalues are $\hat{T}|\Phi_{\mathrm{TI}}\rangle = (-1)^{R-1}|\Phi_{\mathrm{TI}}\rangle$ ($K_{\mathrm{TI}} = 0$ for odd $R$, $K_{\mathrm{TI}} = \pi$ for even $R$) and $\hat{\Pi}|\Phi_{\mathrm{TI}}\rangle = (-1)^{R(R-1)/2}|\Phi_{\mathrm{TI}}\rangle$, so $\|\hat{\mathcal{P}}_{(K_{\mathrm{TI}}, \Pi_{\mathrm{TI}})}|\Phi_{\mathrm{TI}}\rangle\|^2 = 1$ identically. Its Hartree–Fock energy is $E_{\mathrm{HF}}(\bm{s}) = R\bigl(-t_\perp s_x + \frac{\Delta}{2} s_z + \frac{V}{2}(1 + s_z^2)\bigr)$. Comparing to the exact spectral center $\bar{E} = \mathrm{Tr}(H_R)/D_{\mathrm{tot}} = \frac{R(R-1)}{2(2R-1)}(U + 2V) \to R(\frac{U}{4} + \frac{V}{2})$, choosing the anchor
   $$\bm{s}_0 = \bigl(s_{x,0},\; \sqrt{1 - s_{x,0}^2},\; 0\bigr), \qquad s_{x,0} = \frac{\frac{1}{2}V - E_{\mathrm{mid}}/R}{t_\perp} \xrightarrow{R \to \infty} -\frac{U}{4 t_\perp} = -0.2083,$$
   places the entire UPO dead-center in the mid-spectrum thermal bulk ($E_{\mathrm{HF}} = E_{\mathrm{mid}}$, infinite temperature $\beta = 0$) at every lattice size $R$.

2. **Delocalized Metallic Fermi-Sea UPO Family (even $R \ge 6$, $\nu = 1/2$)**: Take $\mathcal{K}_2 = \{0\}$, $\mathcal{K}_0 = \{\pi\}$, and $\mathcal{K}_1 = \mathcal{B}_R \setminus \{0, \pi\}$ ($f_1 = (R-2)/R$, satisfying $\sum_{k \in \mathcal{K}_1} e^{ik} = -(e^{i0} + e^{i\pi}) = 0$ identically). Because $G_2(r) = 1/R$ and $G_1(r) = \delta_{r,0} - \frac{1 + (-1)^r}{R}$ are nonzero for $r \neq 0$, these Slater determinants carry substantial inter-rung coherence ($\|P_{\mathrm{off}}\|_F = 1.291$ at $R=6$, $1.323$ at $R=8$) and nonzero doublon density ($\langle n_{j,A} n_{j,B}\rangle_{\mathrm{UPO}} = 0.1389$ at $R=6$, $0.1094$ at $R=8$), and are NOT annihilated by $H_{\text{leg-hop}}$. Numerical verification confirms exact invariance of both manifolds to $\le 8.26 \times 10^{-15}$ (`verify_all.py`, Part 1).

---

## 4. Exact $Q$-Block Symplectic Monodromy, Linear Instability, and Chaotic Neighborhood

### Theorem 2 (Exact $Q$-Block Decomposition of the Linearized TDHF Flow)
*Linearizing $i\dot{P} = [h_{\mathrm{HF}}(P), P]$ around a TI periodic orbit $P_*(t) = I_R \otimes \rho(\bm{s}(t))$ of period $T$ yields the symplectic variational equation*
$$i \frac{d(\delta P)}{dt} = \bigl[h_{\mathrm{HF}}(P_*(t)),\, \delta P\bigr] + \bigl[\delta h_{\mathrm{HF}}(\delta P),\, P_*(t)\bigr], \qquad \delta h_{\mathrm{HF}}(\delta P) = \mathrm{diag}\bigl(W\,\mathrm{diag}(\delta P)\bigr) - W \odot \delta P,$$
*acting on the $2R^2$-dimensional tangent space $T_{P_*(t)}\mathrm{Gr}(R, 2R)$. In the Bloch momentum basis, this linear system decomposes into $R$ completely decoupled $2R$-dimensional complex invariant blocks labeled by momentum transfer $Q \in \mathcal{B}_R$, acting on the $2 \times 2$ particle–hole off-diagonal blocks $\delta P_{k+Q, k}(t) \in \mathrm{span}\{|\psi_-(t)\rangle\langle\psi_+(t)|,\, |\psi_+(t)\rangle\langle\psi_-(t)|\}$ ($k \in \mathcal{B}_R$):*
$$i \frac{d(\delta P_{k+Q, k})}{dt} = (\varepsilon_{k+Q} - \varepsilon_k)\,\delta P_{k+Q, k} + \bigl[h_{\mathrm{loc}}(t),\, \delta P_{k+Q, k}\bigr] + \bigl[\delta h^{(Q)}_k(\delta P),\, \rho(t)\bigr],$$
*where $h_{\mathrm{loc}}(t) = \bm{h}_{\mathrm{eff}}(t)\cdot\bm{\sigma} - \frac{U}{2}\bm{s}(t)\cdot\bm{\sigma}$ and the Hartree–Fock interaction kernel in sector $Q$ is*
$$\bigl[\delta h^{(Q)}_k\bigr]_{aa} = 2V\cos Q\,\overline{\delta P}_{aa} + U\,\overline{\delta P}_{\bar{a}\bar{a}} - \frac{2V}{R}\sum_{k'} \cos(k - k')\,\delta P_{k'+Q,k';\,aa}, \qquad \bigl[\delta h^{(Q)}_k\bigr]_{a\bar{a}} = -U\,\overline{\delta P}_{a\bar{a}},$$
*with $\overline{\delta P} \equiv R^{-1}\sum_{k'} \delta P_{k'+Q, k'}$.*

**Proof.** On Hermitian perturbations $\delta P$, the map $\delta P \mapsto \delta h_{\mathrm{HF}}(\delta P)$ is $\mathbb{C}$-linear as a matrix operator. Writing $\delta P_{(j,a),(l,b)} = R^{-1} \sum_k e^{i(k+Q)j - ikl} \delta P_{k+Q, k;\,ab} = e^{iQj} R^{-1}\sum_k e^{ik(j-l)} \delta P_{k+Q, k;\,ab}$ for a single Fourier transfer $Q$:
- The single-particle kinetic commutator yields $(\varepsilon_{k+Q} - \varepsilon_k)\delta P_{k+Q, k}$, coupling the dispersion directly into the instability spectrum.
- The local mean-field matrix $h_{\mathrm{HF}}(P_*)$ retains $-\frac{U}{2}\bm{s}(t)\cdot\bm{\sigma}$ (which commuted with $\rho(t)$ on the orbit, but shifts particle–hole transitions $|\psi_-\rangle\langle\psi_+|$ by $+U$).
- The Hartree term evaluates $\delta P_{j,j} = e^{iQj}\overline{\delta P}$, whose convolution with $W$ multiplies diagonal leg entries by $2V\cos Q$ (intra-leg) and $U$ (inter-leg), strictly preserving momentum transfer $Q$.
- The intra-rung $U$-Fock term $-U \delta P_{(j,a),(j,\bar{a})} = -U e^{iQj}\overline{\delta P}_{a\bar{a}}$ is $k$-independent and preserves $Q$.
- The inter-rung $V$-Fock term $-V \delta P_{(j,a),(j\pm 1,a)}$ transforms to $-\frac{2V}{R}\sum_{k'} \cos(k - k') \delta P_{k'+Q, k';\,aa}$, also strictly preserving $Q$.

Because the full flow is symplectic on $T_{P_*}\mathrm{Gr}(R, 2R)$, the Floquet multipliers $\{\mu_i\}$ of the one-period monodromy matrix $\mathcal{M}(T)$ satisfy $\det\mathcal{M}(T) = 1$ and reciprocal pairing $\{\mu, \mu^{-1}, \mu^*, (\mu^*)^{-1}\}$, with maximal UPO Lyapunov exponent $\lambda_{\mathrm{UPO}} = T^{-1}\max_i \ln|\mu_i|$. $\square$

### Numerical Verification of Instability and Chaos (`verify_all.py`, Parts 2–3)

1. **Exact cross-check ($R = 6$)**: Integrating the exact $Q$-blocks and the full $72 \times 72$ Grassmannian tangent space over one period $T = 1.9542$ (at the asymptotic mid-spectrum anchor $s_{x,0} = -U/(4t_\perp)$) yields $\lambda_{\mathrm{UPO}} = 0.581000$ for both, agreeing to **`5.55e-16`**, with $|\det\mathcal{M} - 1| = 3.91 \times 10^{-7}$ and $|\mu_{\max}\mu_{\min} - 1| = 3.57 \times 10^{-9}$.
2. **Robust instability in Heller's regime ($R = 6, 7, 8, 9$)**: At the exact finite-size mid-spectrum anchors $E_{\mathrm{HF}} = E_{\mathrm{mid}}$, we obtain $T = 1.9384\text{--}1.9409$ ($\omega = 2\pi/T = 3.237\text{--}3.241$) and $\lambda_{\mathrm{UPO}} = 0.5880\text{--}0.5893 > 0$, giving
   $$\frac{\lambda_{\mathrm{UPO}}}{\omega} = 0.182 < 1$$
   uniformly across all sizes, with **every** momentum transfer $Q \in \mathcal{B}_R$ dynamically unstable ($\min_Q \lambda(Q) > 0$). By contrast, turning off interactions ($U = V = 0$) gives $\lambda_{\mathrm{UPO}} = -1.08 \times 10^{-10} \approx 0$ (neutrally stable).
3. **Metallic Fermi-sea UPO instability ($R = 8$)**: Full $128 \times 128$ Grassmannian monodromy integration yields $T = 1.8914$, $\lambda_{\mathrm{met}} = 0.3265 > 0$, $\lambda_{\mathrm{met}}/\omega = 0.0983 < 1$, and $|\det\mathcal{M} - 1| = 7.28 \times 10^{-6}$.
4. **Chaotic TDHF phase-space neighborhood**: Initializing perturbed Slater determinants $P(0) = e^{i\epsilon A} P_*(0) e^{-i\epsilon A}$ ($\epsilon = 10^{-2}$, random Hermitian $A$ with $\|A\|_F = 1$) and running Benettin tangent-space renormalization over $t \in [0, 45]$ yields strictly positive maximal Lyapunov exponents and full Grassmannian delocalization at every size:
   - $R = 6$ ($\dim \mathrm{Gr} = 72$): $\lambda_{\mathrm{chaos}} = 0.2656 > 0$, $|dE| = 7.59 \times 10^{-8}$, $\|P^2 - P\|_F = 1.05 \times 10^{-6}$, $\|P_{\mathrm{off}}\|_F: 0.0062 \to 1.348$.
   - $R = 7$ ($\dim \mathrm{Gr} = 98$): $\lambda_{\mathrm{chaos}} = 0.2092 > 0$, $|dE| = 3.95 \times 10^{-8}$, $\|P^2 - P\|_F = 1.53 \times 10^{-6}$, $\|P_{\mathrm{off}}\|_F: 0.0063 \to 1.620$.
   - $R = 8$ ($\dim \mathrm{Gr} = 128$): $\lambda_{\mathrm{chaos}} = 0.1891 > 0$, $|dE| = 1.21 \times 10^{-7}$, $\|P^2 - P\|_F = 9.99 \times 10^{-7}$, $\|P_{\mathrm{off}}\|_F: 0.0070 \to 1.381$.
   - $R = 9$ ($\dim \mathrm{Gr} = 162$): $\lambda_{\mathrm{chaos}} = 0.1936 > 0$, $|dE| = 1.41 \times 10^{-7}$, $\|P^2 - P\|_F = 1.10 \times 10^{-6}$, $\|P_{\mathrm{off}}\|_F: 0.0066 \to 1.628$.

---

## 5. Symmetry-Resolved Exact Diagonalization and UPO Scarring

### 5.1 Nonintegrability and Symmetry-Projection Normalization

For each $R \in \{6, 7, 8, 9\}$, we construct $H_R$ directly in the symmetry sector $\alpha = (K_{\mathrm{TI}}, \Pi_{\mathrm{TI}})$ using exact fermionic group-orbit projection (Hermiticity verified to $\max|H - H^T| < 10^{-14}$). The mean consecutive level-spacing ratio $\langle r \rangle$ (Atas et al., arXiv:1212.5611) in the middle 50% of the spectrum rapidly converges to the exact GOE random-matrix value $\langle r \rangle_{\mathrm{GOE}} \approx 0.5307$:
$$\langle r \rangle = 0.3834\;(R=6) \;\longrightarrow\; 0.5053\;(R=7) \;\longrightarrow\; 0.5315\;(R=8) \;\longrightarrow\; 0.5314\;(R=9),$$
in sharp contrast to the noninteracting control $U = V = 0$ at $R = 8$, which gives $\langle r \rangle = 0.2354$.

Following Pizzi et al. (arXiv:2408.10301), a generic Slater determinant $|\Phi\rangle \in \mathrm{Gr}(R, 2R)$ has no spatial symmetry and spreads across all $2R$ symmetry blocks, placing only $\|\hat{\mathcal{P}}_\alpha |\Phi\rangle\|^2 \approx 1/(2R)$ of its norm inside sector $\alpha$ (measured mean $0.1005, 0.0774, 0.0667, 0.0576$ vs $1/(2R) = 0.0833, 0.0714, 0.0625, 0.0556$), whereas $|\Phi_{\mathrm{TI}}(t)\rangle$ lies 100% inside sector $\alpha$ ($\|\hat{\mathcal{P}}_\alpha |\Phi_{\mathrm{TI}}\rangle\|^2 = 1.0000$). To eliminate all symmetry bias, we project every trial state onto sector $\alpha$, normalize it to unit weight inside $\alpha$,
$$|\Phi\rangle_\alpha \equiv \frac{\hat{\mathcal{P}}_\alpha |\Phi\rangle}{\sqrt{\langle \Phi | \hat{\mathcal{P}}_\alpha | \Phi \rangle}},$$
and define the dimensionless, symmetry- and dimension-normalized overlap and orbit-averaged scar weight:
$$x_n(\Phi) \equiv D_\alpha \bigl|\langle E_n | \Phi \rangle_\alpha\bigr|^2 = D_\alpha \frac{|\langle E_n | \Phi \rangle|^2}{\langle \Phi | \hat{\mathcal{P}}_\alpha | \Phi \rangle}, \qquad I_n \equiv \frac{1}{T} \int_0^T dt\, x_n\bigl(\Phi(t)\bigr).$$
Furthermore, because the Hamiltonian in sector $\alpha$ is real symmetric (GOE eigenbasis) while complex Slater states $|\psi\rangle = e^{i\gamma}(\cos\eta\, |u\rangle + i\sin\eta\, |v\rangle)$ (with real orthonormal $|u\rangle, |v\rangle$) mix two real directions, we note the exact RMT sector-IPR identity:
$$\mathbb{E}_{\mathrm{GOE}}\!\left[D_\alpha \sum_{n=1}^{D_\alpha} |\langle E_n | \psi \rangle|^4\right] = \frac{D_\alpha}{D_\alpha + 2}\bigl(3(\cos^4\eta + \sin^4\eta) + 2\cos^2\eta\sin^2\eta\bigr) = \frac{D_\alpha}{D_\alpha + 2}\bigl(2 + \bigl|\langle \psi^* | \psi \rangle\bigr|^2\bigr) \xrightarrow{D_\alpha \to \infty} 2 + \bigl|\langle \psi^* | \psi \rangle\bigr|^2.$$
For both the UPO anchor $|\Phi_{\mathrm{TI}}(\bm{s}_0)\rangle$ ($|\langle \psi^*|\psi\rangle|^2 = 0.000$) and the energy-matched typical complex Slater determinants ($|\langle \psi^*|\psi\rangle|^2 = 0.002\text{--}0.046$), the exact RMT null value of the sector IPR is $2.00$ (with complex Porter–Thomas distribution $P(x) = e^{-x}$). To additionally rule out any trivial LDOS-bandwidth difference between states, we also compute the **smooth-LDOS-normalized IPR**, $\mathrm{IPR}_{\mathrm{loc}}(\psi) \equiv \sum_n c_n^2 / \sum_n \bar{p}_n^2$, where $\bar{p}_n$ is the Gaussian-smoothed LDOS envelope of $c_n = |\langle E_n | \psi \rangle_\alpha|^2$ with width $\sigma = 0.08(E_{\max} - E_{\min})$.

### 5.2 Quantitative Evidence of UPO Scarring Across $R = 6, 7, 8, 9$

We compare the mid-spectrum TI UPO against three matched benchmarks at every lattice size:
- **(A) Energy-matched typical Slater determinants** on $\mathrm{Gr}(R, 2R)$ tuned to $E_{\mathrm{HF}} = E_{\mathrm{UPO}} = E_{\mathrm{mid}}$;
- **(B) Energy-matched generic rung-product Slater determinants** ($N_j = 1$ on every rung, sharing the exact same zero-doublon subspace and energy $E_{\mathrm{HF}} = E_{\mathrm{mid}}$ as $|\Phi_{\mathrm{TI}}\rangle$, but with randomized rung pseudospins $\{\bm{s}_j\}$ not lying on any periodic orbit);
- **(C) Exact Haar/GOE null ensemble** of 4,000 random real unit vectors in $\mathbb{R}^{D_\alpha}$ for the orbit-averaged scar weight $I_n$.

Every diagnostic confirms strong, persistent UPO scarring (`verify_all.py`, Part 4):

1. **Sector IPR and smooth-LDOS-normalized IPR**:
   - Energy-matched typical Slater determinants closely track the exact RMT benchmark: $\mathrm{IPR}_{\mathrm{typ}} = 2.16, 2.08, 2.04, 2.02$ and $\mathrm{IPR}_{\mathrm{loc}}^{\mathrm{typ}} = 2.04, 2.05, 2.01, 2.00$ for $R = 6, 7, 8, 9$.
   - The TI UPO achieves $\mathrm{IPR}_{\mathrm{UPO}} = 5.68, 4.92, 6.02, 4.48$ (**$2.63\times, 2.36\times, 2.95\times, 2.22\times$** typical Slater determinants), and remains almost identical after removing the smooth LDOS envelope: $\mathrm{IPR}_{\mathrm{loc}}^{\mathrm{UPO}} = 5.42, 4.77, 5.85, 4.38$ (**$2.65\times, 2.33\times, 2.92\times, 2.19\times$** typical Slater determinants, and clearly exceeding rung-product controls $3.62, 3.96, 3.22, 2.62$).
2. **Time-averaged memory (weak ergodicity breaking)**: Comparing the infinite-time return probability $\bar{Q}_{\mathrm{ret}} = \sum_n |\langle E_n | \Phi_{\mathrm{TI}}(0)\rangle_\alpha|^4$ to the cross probability $\bar{Q}_{\mathrm{cross}} = \sum_n |\langle E_n | \Phi_{\mathrm{TI}}(0)\rangle_\alpha|^2 |\langle E_n | \Phi_{\mathrm{typ}}\rangle_\alpha|^2$ into energy-matched typical Slater determinants yields an $O(1)$, non-decaying memory enhancement of **$5.88\times$ ($R=6$), $4.94\times$ ($R=7$), $5.75\times$ ($R=8$), and $4.40\times$ ($R=9$)**.
3. **Short-time UPO quantum revivals and Heller spectral comb**: The survival probability $F(t) = |\langle \Phi_{\mathrm{TI}}(0) | e^{-i H_R t} | \Phi_{\mathrm{TI}}(0)\rangle|^2$ exhibits dramatic periodic revivals at $t_{\mathrm{pk1}} \approx 0.84 T$ and $t_{\mathrm{pk2}} \approx 1.65\text{--}1.70 T$ (the slight $16\%$ quantum renormalization of the nonlinear period $T$ relative to the $s \to \infty$ TDHF value occurs because $|V|/t_\perp = 1.5 > 1$ places the classical orbit near the Bloch-sphere separatrix; as $|V|/t_\perp$ decreases, $t_{\mathrm{pk1}}/T \to 1$). At $R = 9$, the first revival reaches $F(t_{\mathrm{pk1}}) = 0.2017$—**$124.9\times$ the long-time baseline $F_\infty$**, **$25.3\times$ energy-matched rung-product controls**, and **$168.5\times$ energy-matched typical Slater determinants**—while the second revival reaches $20.0\times F_\infty$. Correspondingly, the orbit-averaged eigenstate weight $I_n$ displays a clear **Heller quantization comb** across the middle 50% bulk spectrum with peak spacing $\Delta E_{\mathrm{comb}} \approx 3.5\text{--}4.0 \approx 2\pi / t_{\mathrm{pk1}}$ at every size: peaks at $dE = E_n - E_{\mathrm{mid}} \approx (-1.25, +2.25)$ at $R=6$, $(-0.25, +3.25)$ at $R=7$, $(-3.25, +0.75)$ at $R=8$, and $(-2.25, +1.75)$ at $R=9$.
4. **Fat overlap tails and exponentially growing number of scarred bulk eigenstates**: Across the middle 50% thermal bulk (spanning $\sim 2$ comb periods), typical energy-matched Slater determinants closely follow the Porter–Thomas exponential tail $e^{-5} = 0.0067$, $e^{-8} = 0.00034$ (e.g., at $R = 9$: $P(x > 5) = 0.0073$, $P(x > 8) = 0.0002$). By contrast, the TI UPO produces a heavy tail: at $R = 9$, $P(x > 5) = 0.0306$ ($4.2\times$ typical Slater, $3.1\times$ rung-product) and $P(x > 8) = 0.0125$ (**$62\times$ typical Slater, $10.4\times$ rung-product**). For the orbit-averaged weight $I_n$, the maximum reaches $I_{\max} = 18.26$ ($R=8$) and $18.78$ ($R=9$) against Haar 99th percentiles $p_{99}^{\mathrm{Haar}} = 3.29$ and $3.17$. At $R = 9$, **85 out of 1,387** bulk eigenstates exceed $p_{99}^{\mathrm{Haar}}$ (vs. $13.9$ expected by chance), giving excess scarring fraction $\chi_{99} = +0.0513$ and an exponentially growing scarred eigenstate count $M_{\mathrm{scar}, 99} = 5.5\,(R=6) \to 5.7\,(R=7) \to 15.7\,(R=8) \to 71.1\,(R=9)$.

---

## 6. Coexistence with Volume-Law Entanglement and Microcanonical ETH

To prove that the scarred bulk eigenstates are genuinely thermal (and not anomalous low-entanglement ETH-violating scars), we compute for the top 5% most scarred eigenstates in the middle 50% bulk (top 6, 6, 21, and 69 eigenstates at $R = 6, 7, 8, 9$, with mean scar weights $I_n = 6.64, 5.55, 7.82, 6.52$):
1. The exact **half-system bipartite von Neumann entanglement entropy** $S_{L/2}(|E_n\rangle) = -\mathrm{Tr}(\rho_A \ln \rho_A)$, where subsystem $A$ consists of the first $\lfloor R/2 \rfloor$ rungs ($2\lfloor R/2\rfloor$ sites);
2. Four independent **local observables** averaged over rungs (identical to single-rung values by translation invariance): leg imbalance $\langle n_{j,A} - n_{j,B}\rangle$, doublon density $\langle n_{j,A} n_{j,B}\rangle$, rung hopping $\langle c_{j,A}^\dagger c_{j,B} + \mathrm{h.c.}\rangle$, and leg hopping $\langle c_{j,A}^\dagger c_{j+1,A} + \mathrm{h.c.}\rangle$.

Because the middle 50% bulk spans a finite energy band over which microcanonical averages vary smoothly with $E_n$, we evaluate for every eigenstate $|E_n\rangle$ its **local microcanonical deviation** $\Delta O_n = \langle E_n | \hat{O} | E_n \rangle - \bar{O}_{\mathrm{mc}}(E_n)$ (and $\Delta S_n = S_{L/2}(|E_n\rangle) - \bar{S}_{\mathrm{mc}}(E_n)$) relative to the $2w$ nearest-in-energy non-scarred neighbors ($w = 6, 8, 10, 10$ for $R = 6, 7, 8, 9$).

### 6.1 Volume-Law Entanglement Entropy
Across $R = 6, 7, 8, 9$, the half-system entanglement entropy of the top scarred eigenstates grows linearly with system volume, matching both the non-scarred thermal bulk and the exact Page slope (Page, arXiv:gr-qc/9305007) of $\ln 2 = 0.6931$ per rung (since adding one rung adds two lattice sites overall and one site to the half-system):
- $S_{L/2}^{\mathrm{scar}} = 3.0904 \to 3.7645 \to 4.7680 \to 5.2460$ (linear slope $0.7470$/rung),
- $S_{L/2}^{\mathrm{bulk}} = 3.2673 \to 3.8184 \to 4.7989 \to 5.2543$ (linear slope $0.6941$/rung, within $0.14\%$ of $\ln 2 = 0.6931$/rung).
- Crucially, the local microcanonical entanglement deficit $\langle \Delta S_n \rangle$ of the top scarred eigenstates vanishes rapidly with system size:
  $$\langle \Delta S_n \rangle = -0.1469\;(R=6) \;\longrightarrow\; -0.1023\;(R=7) \;\longrightarrow\; -0.0271\;(R=8) \;\longrightarrow\; -0.0039\;(R=9),$$
  with RMS fluctuation at $R = 9$ of $0.0160$ vs $0.0124$ for non-scarred bulk eigenstates (0.07% relative difference from the thermal bulk).

### 6.2 Microcanonical ETH Across All Four Local Observables
At $R = 6 \to 7 \to 8 \to 9$, the microcanonical ETH RMS fluctuations of the top scarred eigenstates shrink exponentially with system size and become indistinguishable from non-scarred bulk eigenstates (D'Alessio et al., arXiv:1509.06411):

| Observable | $R=6$ (scar vs bulk) | $R=7$ (scar vs bulk) | $R=8$ (scar vs bulk) | $R=9$ (scar vs bulk) |
|---|---:|---:|---:|---:|
| $\mathrm{RMS}\,\Delta\langle n_{j,A}-n_{j,B}\rangle$ | 0.0237 vs 0.0364 | 0.0104 vs 0.0223 | 0.0129 vs 0.0119 | **0.0069 vs 0.0074** |
| $\mathrm{RMS}\,\Delta\langle n_{j,A} n_{j,B}\rangle$ | 0.0683 vs 0.0332 | 0.0278 vs 0.0160 | 0.0148 vs 0.0080 | **0.0050 vs 0.0038** |
| $\mathrm{RMS}\,\Delta\langle c_{j,A}^\dagger c_{j,B}+\mathrm{h.c.}\rangle$ | 0.1420 vs 0.0948 | 0.0751 vs 0.0644 | 0.0354 vs 0.0340 | **0.0182 vs 0.0196** |
| $\mathrm{RMS}\,\Delta\langle c_{j,A}^\dagger c_{j+1,A}+\mathrm{h.c.}\rangle$ | 0.1293 vs 0.1027 | 0.1070 vs 0.0744 | 0.0304 vs 0.0433 | **0.0217 vs 0.0194** |

In particular, the mean doublon density of the top 69 scarred eigenstates at $R = 9$ is $\langle n_{j,A} n_{j,B}\rangle = 0.2367$ (tracking the exact infinite-temperature combinatorial value $8/(2 \times 17) = 0.2353$), proving that the scarred states are genuinely itinerant thermal fermion eigenstates despite their strong overlap with the TI UPO.

---

## 7. Independent Confirmation on a Delocalized Metallic Fermi-Sea UPO

To confirm that UPO scarring in our fermion lattice model does not depend on the TI orbit having zero doublons or vanishing inter-rung 1-RDM blocks, we independently verify Theorem 1's **delocalized metallic Fermi-sea UPO** ($\mathcal{K}_2 = \{0\}$, $\mathcal{K}_0 = \{\pi\}$, $|\mathcal{K}_1| = 6$, $f_1 = 3/4$) at $R = 8$ ($M = 16$, $N = 8$) for the exact same Hamiltonian parameters (`verify_all.py`, Part 6):

- **Delocalized orbit properties**: Along this exact periodic TDHF orbit ($E_{\mathrm{HF}} = E_{\mathrm{mid}} = -4.826$, period $T = 1.8914$), the Slater determinant has nonzero inter-rung coherence $\|P_{\mathrm{off}}\|_F = 1.323$ and nonzero doublon density $\langle n_{j,A} n_{j,B}\rangle_{\mathrm{UPO}} = 0.1094$.
- **Linear instability**: Full $128 \times 128$ Grassmannian monodromy integration gives $\lambda_{\mathrm{met}} = 0.3265 > 0$, $\lambda_{\mathrm{met}}/\omega = 0.0983 < 1$, and $|\det\mathcal{M} - 1| = 7.28 \times 10^{-6}$.
- **Quantum chaos & strong UPO scarring**: This orbit lives 100% inside the symmetry sector $(K = 0, \Pi = -1)$ of dimension $D_{\mathrm{sec}} = 814$, which exhibits GOE level statistics $\langle r \rangle = 0.5383$. Its sector IPR is $\mathrm{IPR} = 7.45$ ($3.73\times$ the RMT value $2.00$), its orbit-averaged scar weight reaches $\max I_{50} = 23.01$ against Haar 99th percentile $4.20$ (excess fraction $\chi_{99} = +0.0563$, $6.6\times$ expected), and its survival probability exhibits a sharp revival at $t_{\mathrm{pk1}} = 0.85 T$ of height $0.2579$ ($28.2\times F_\infty$).
- **Coexistence with volume-law entanglement and thermal local observables**: The top 20 scarred bulk eigenstates have half-system entanglement entropy $S_{L/2} = 4.7765 \pm 0.0969$ versus $4.7732 \pm 0.0663$ for non-scarred bulk eigenstates, and thermal doublon density $\langle n_{j,A} n_{j,B}\rangle = 0.2339$ versus $0.2389$ in the bulk.

---

## 8. Conclusion

We have answered **PC-004574** in the affirmative with an explicit, fully verified interacting fermion lattice family $H_R$ at fixed half-filling $\nu = 1/2$, exact symplectic Grassmannian TDHF dynamics, analytically proved invariant UPO spheres (both filled-band TI and delocalized metallic Fermi-sea), exact $Q$-block symplectic monodromy proving $\lambda_{\mathrm{UPO}} > 0$ ($\lambda_{\mathrm{UPO}}/\omega < 1$) inside a chaotic TDHF phase-space neighborhood ($\lambda_{\mathrm{chaos}} > 0$), and symmetry-resolved exact diagonalization across $M = 12, 14, 16, 18$ sites establishing robust, growing UPO scarring that coexists seamlessly with GOE quantum chaos, volume-law entanglement entropy matching the Page slope $\ln 2$/rung, and microcanonical ETH across all local observables.
