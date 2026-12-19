# A regulated displaced-frame scheme and a posteriori photon-truncation error certificate for simultaneous laser depletion and overlapping radiation

> **Scope (partial result).** This work constructs a **finite-regulator displaced-frame evolution scheme** for Coulomb-gauge QED coupled to an intense coherent radiation pulse in overlapping frequency bands, together with a rigorous **a posteriori photon-truncation error certificate** bounding both the mean-field laser depletion error and the full outgoing photon-spectrum error (including coherent–radiation interference). General analytical tractability in the full strong-field QED nonlinear backreaction and many-body cascade regime is **not** established: as demonstrated quantitatively in our dynamical Dirac charged-matter benchmarks below, while the residual photon basis dimension $\binom{M+K}{K}$ is independent of the initial coherent occupation $|\alpha(0)|^2$, both the matter Hilbert-space dimension $d_f$, the current-fluctuation norm $\sum_i \|B_i\|^2$, and the cutoff $K$ needed for a target tolerance grow with the active matter basis size $N_f$ and overlapping radiation mode count $M$.

---

## 1. Regulated displaced-frame dynamics

Fix a finite spatial box, $M$ transverse radiation modes $i \in \{1,\ldots,M\}$ of positive frequencies $\omega_i > 0$, and a finite-dimensional charged-matter Hilbert space $\mathcal{H}_f$ (for example, a finite fermion basis with both positive- and negative-energy spinor orbitals and the reference Dirac sea filled). Project the Coulomb-gauge Hamiltonian with these cutoffs, normal-ordering the charge against the reference sea. In units $\hbar = 1$,
$$H = H_f + \sum_{i=1}^M \left(\omega_i a_i^\dagger a_i + a_i^\dagger J_i + J_i^\dagger a_i\right),$$
where $H_f = H_f^\dagger \in \mathcal{B}(\mathcal{H}_f)$ includes the free matter Hamiltonian and the projected instantaneous Coulomb interaction, and $J_i \in \mathcal{B}(\mathcal{H}_f)$ is minus the integrated Dirac current against the conjugate normalized transverse mode function (including its $1/\sqrt{2\omega_i}$ factor). Each $J_i$ is a bounded matrix at fixed regulator and need not be Hermitian for traveling-wave modes. Initial data are the matter state and the complex coherent amplitudes $\alpha(0) \in \mathbb{C}^M$ (with phases); mixed beams can be treated by purification. This is a regulated prediction requiring separate convergence checks in box volume, matter basis, and mode cutoffs.

Factor the full Schrödinger state using the multimode Weyl displacement operator $D(\alpha) = \exp\!\big[\sum_{i=1}^M (\alpha_i a_i^\dagger - \bar\alpha_i a_i)\big]$:
$$\Psi(t) = e^{i\varphi(t)} D(\alpha(t))\,\chi(t),$$
where $\varphi(t) \in \mathbb{R}$ is a real scalar phase satisfying $\dot\varphi = -\sum_i[\omega_i|\alpha_i|^2 + \mathrm{Im}(\dot\alpha_i\bar\alpha_i)]$ (dropping out of all physical observables). Using $D^\dagger a_i D = a_i + \alpha_i$ and $i D^\dagger \partial_t D = \sum_i[i\dot\alpha_i a_i^\dagger - i\dot{\bar\alpha}_i a_i - \mathrm{Im}(\dot\alpha_i\bar\alpha_i)]$, the coefficient of $a_i^\dagger$ in $D^\dagger H D - i D^\dagger \partial_t D$ is $J_i + \omega_i \alpha_i - i\dot\alpha_i$.

In the truncated scheme at total residual photon cutoff $K \in \mathbb{Z}_{\ge 0}$, let $P_{\le K}$ project onto $\mathcal{H}_{\le K} = \mathcal{H}_f \otimes \mathrm{span}\{|\mathbf{n}\rangle : \sum_{i=1}^M n_i \le K\}$. Evolve the complex coherent amplitudes $\alpha_i(t)$ and the normalized residual state $\chi_K(t) \in \mathcal{H}_{\le K}$ via the self-consistent mean-field centering rule
$$i\dot\alpha_i = \omega_i \alpha_i + c_i(t), \qquad c_i(t) := \langle J_i \rangle_{\chi_K(t)},$$
$$i\partial_t \chi_K = P_{\le K} H'(t)\,\chi_K, \qquad H'(t) = H_f + \sum_{i=1}^M \Big[\bar\alpha_i J_i + \alpha_i J_i^\dagger + \omega_i n_i + a_i^\dagger B_i(t) + B_i(t)^\dagger a_i\Big],$$
where $n_i = a_i^\dagger a_i$ and $B_i(t) := J_i - c_i(t) I_{\mathcal{H}_f}$ is the centered current-fluctuation operator. Starting from the residual vacuum $\chi_K(0) = |\psi_f(0)\rangle \otimes |\mathbf{0}\rangle$, this couples mean-field laser acceleration and depletion to coherent emission and pair creation without double-counting emitted photons as an external field. Even with this centering rule, retain $b_i := \langle a_i \rangle_{\chi_K}$ in observable readouts. The total state dimension is
$$\dim(\mathcal{H}_{\le K}) = d_f \binom{M+K}{K},$$
whose photon factor $\binom{M+K}{K}$ is independent of the input coherent occupation $|\alpha(0)|^2$. As quantified in Section 5, this removes the large-$|\alpha(0)|$ Fock barrier at small residual occupation, while offering no guarantee of polynomial cost when $d_f$, $M$, or the required residual shell $K$ grows in a dense many-body cascade.

---

## 2. Overlap-safe observables and energy balance

In the displaced frame, the full one-body photon amplitude and total outgoing photon count in mode $i$ are
$$m_i := \langle \Psi | a_i | \Psi \rangle = \alpha_i + b_i, \qquad \mathcal{N}_i := \langle \Psi | a_i^\dagger a_i | \Psi \rangle = |m_i|^2 + n_{\text{conn}, i}, \qquad n_{\text{conn}, i} := \langle n_i \rangle_\chi - |b_i|^2,$$
where all residual expectations are evaluated in $\chi$. The total mean-field energy loss is $\Delta E_{\text{mf}} := \sum_{i=1}^M \omega_i\big(|\alpha_i(0)|^2 - |m_i|^2\big)$ (or a restricted loss after specifying an outgoing pulse-mode projector). Coherent scattering interferes directly with the incident wave, and indistinguishable photons in overlapping modes cannot be tagged by origin; mode mixing uses the full one-body matrix $\langle a_i^\dagger a_j\rangle$ with the same outer-product subtraction $m_i^* m_j$.

In the exact theory, time-independence of $H$ implies exact conservation of total energy $E_{\text{tot}} = E_{\text{mf}} + E_{\text{conn}} + E_{\text{matter+int}}$, where $E_{\text{mf}} = \sum_i \omega_i |m_i|^2$, $E_{\text{conn}} = \sum_i \omega_i (\langle n_i \rangle_\chi - |b_i|^2)$, and $E_{\text{matter+int}} = \langle H_f + \sum_i [(a_i^\dagger + \bar\alpha_i)J_i + J_i^\dagger(a_i + \alpha_i)]\rangle_\chi$. Hence the exact mean-field loss equals the gain in connected field energy plus the change in matter-and-interaction energy:
$$\Delta E_{\text{mf}} = \Delta E_{\text{conn}} + \Delta E_{\text{matter+int}}.$$
Monitoring $E_{\text{bal}} := |E_{\text{tot}}(t) - E_{\text{tot}}(0)|$ at finite $K$ provides an independent diagnostic alongside the rigorous residual certificate.

---

## 3. A posteriori photon-truncation error certificate

For the computed trajectory $\alpha(t)$ (and driving $c_i(t) = i\dot\alpha_i - \omega_i\alpha_i$), compare $\chi_K(t)$ against the **exact untruncated evolution** $\chi_{\text{ex}}(t)$ solving $i\partial_t \chi_{\text{ex}} = H'(t)\chi_{\text{ex}}$ with $\chi_{\text{ex}}(0) = \chi_K(0)$ in the **same prescribed frame** $\alpha(t)$. Because $e^{i\varphi(t)}D(\alpha(t))$ is an exact unitary equivalence for any $C^1$ path $\alpha(t)$ (even when $\alpha(t)$ was generated from the truncated state $\chi_K$), $\Psi_{\text{ex}}(t) = e^{i\varphi(t)} D(\alpha(t))\chi_{\text{ex}}(t) = e^{-iHt}\Psi(0)$ is the exact solution of the original undisplaced Schrödinger equation, and $\Psi_K(t) := e^{i\varphi(t)} D(\alpha(t))\chi_K(t)$ has error $\|\Psi_{\text{ex}}(t) - \Psi_K(t)\| = \|e(t)\|$ where $e(t) := \chi_{\text{ex}}(t) - \chi_K(t)$ satisfies $e(0) = 0$.

Define the equation residual $r(t) := (i\partial_t - H'(t))\chi_K(t)$. For exact projected evolution $i\partial_t \chi_K = P_{\le K} H'(t)\chi_K$, only $a_i^\dagger B_i$ maps out of $\mathcal{H}_{\le K}$, so $r(t)$ lies entirely in the shell $N = \sum_i n_i = K+1$:
$$r(t) = -\sum_{i=1}^M a_i^\dagger B_i(t)\,\Pi_K \chi_K(t), \qquad \|\sqrt{N+1}\,r(t)\| = \sqrt{K+2}\,\|r(t)\|,$$
where $\Pi_K$ projects onto $N = K$. (When using a numerical time integrator, any non-negligible time-stepping residual $r_{\text{num}}$ is added to $r$.) Since $i\partial_t e = H'(t)e - r(t)$ with $H' = (H')^\dagger$, define
$$R(t) := \int_0^t \|r(s)\|\,ds, \qquad W(t) := \int_0^t \left[\|\sqrt{N+1}\,r(s)\| + R(s)\left(\sum_{i=1}^M \|B_i(s)\|^2\right)^{1/2}\right] ds,$$
where $\|B_i(s)\|$ is the operator norm (largest singular value) of $B_i(s) = J_i - c_i(s)I$ on $\mathcal{H}_f$.

**Theorem (A posteriori error bounds).** *For all $t \ge 0$:*
1. *State norm:* $\|e(t)\| \le R(t)$.
2. *Number-weighted norm:* $\|\sqrt{N+1}\,e(t)\| \le W(t)$.
3. *Observable errors:* With $\|a_i \chi_K\| = \sqrt{\langle n_i \rangle_{\chi_K}}$ and $\delta_i := W + R\|a_i\chi_K\|$,
   - *Mean amplitude:* $|m_i^{\text{ex}} - m_i^{(K)}| = |b_i^{\text{ex}} - b_i| \le \delta_i$.
   - *Residual occupation:* $|\langle n_i \rangle_{\chi_{\text{ex}}} - \langle n_i \rangle_{\chi_K}| \le (2\|a_i\chi_K\| + W) W$.
   - *Total outgoing photon spectrum:* $|\mathcal{N}_i^{\text{ex}} - \mathcal{N}_i^{(K)}| \le (2\|a_i\chi_K\| + W)W + 2|\alpha_i|\,\delta_i$.
   - *Total mean-field energy loss:* $|\Delta E_{\text{mf}}^{\text{ex}} - \Delta E_{\text{mf}}^{(K)}| \le \sum_{i=1}^M \omega_i\big(2|m_i^{(K)}| + \delta_i\big)\delta_i$.

*Proof.*
(1) Unitarity of the propagator for $H'(t)$ yields $\frac{d}{dt}\|e\|^2 = 2\,\mathrm{Re}(i\langle e, r\rangle) \le 2\|e\|\|r\|$, giving $\|e(t)\| \le R(t)$ by integration from $e(0) = 0$.
(2) Differentiating $\langle e, (N+1)e\rangle$ gives $\frac{d}{dt}\|\sqrt{N+1}\,e\|^2 = i\langle e, [H', N]e\rangle + 2\,\mathrm{Re}(i\langle (N+1)e, r\rangle)$. Because $H_f$, $\bar\alpha_i J_i + \alpha_i J_i^\dagger$, and $\omega_i n_i$ commute with $N$, $[H', N] = \sum_i (-a_i^\dagger B_i + B_i^\dagger a_i)$, so
$$i\langle e, [H', N]e\rangle = 2\sum_{i=1}^M \mathrm{Im}\langle a_i e, B_i e\rangle \le 2\left(\sum_{i=1}^M \|a_i e\|^2\right)^{1/2}\left(\sum_{i=1}^M \|B_i e\|^2\right)^{1/2} \le 2\|\sqrt{N+1}\,e\|\cdot\|e\|\left(\sum_{i=1}^M \|B_i\|^2\right)^{1/2}.$$
Bounding $|2\,\mathrm{Re}(i\langle (N+1)e, r\rangle)| \le 2\|\sqrt{N+1}\,e\|\,\|\sqrt{N+1}\,r\|$ and using $\|e\| \le R$ yields $\frac{d}{dt}\|\sqrt{N+1}\,e\|^2 \le 2\|\sqrt{N+1}\,e\|[\|\sqrt{N+1}\,r\| + R(\sum_i\|B_i\|^2)^{1/2}]$. Integrating $\frac{d}{dt}\sqrt{\|\sqrt{N+1}\,e\|^2 + \epsilon^2}$ and sending $\epsilon \downarrow 0$ gives $\|\sqrt{N+1}\,e(t)\| \le W(t)$. (For finite time this passes rigorously from an auxiliary finite photon cutoff $N_{\max} \to \infty$.)
(3) Write $\chi_{\text{ex}} = \chi_K + e$ and note $\|a_i e\| \le \|\sqrt{N}\,e\| \le \|\sqrt{N+1}\,e\| \le W$. Then
$$|b_i^{\text{ex}} - b_i| = |\langle \chi_{\text{ex}}, a_i e\rangle + \langle e, a_i \chi_K\rangle| \le \|a_i e\| + \|e\|\|a_i\chi_K\| \le W + R\|a_i\chi_K\| = \delta_i,$$
$$|\langle n_i \rangle_{\chi_{\text{ex}}} - \langle n_i \rangle_{\chi_K}| = \big|\|a_i\chi_{\text{ex}}\|^2 - \|a_i\chi_K\|^2\big| \le \|a_i e\|(2\|a_i\chi_K\| + \|a_i e\|) \le (2\|a_i\chi_K\| + W)W.$$
Since both $\Psi_{\text{ex}}$ and $\Psi_K$ share the same $\alpha_i$, $|\alpha_i|^2$ cancels in $\mathcal{N}_i^{\text{ex}} - \mathcal{N}_i^{(K)} = (\langle n_i\rangle_{\chi_{\text{ex}}} - \langle n_i\rangle_{\chi_K}) + 2\,\mathrm{Re}[\bar\alpha_i(b_i^{\text{ex}} - b_i)]$, and $|\alpha_i(0)|^2$ cancels in $\Delta E_{\text{mf}}^{\text{ex}} - \Delta E_{\text{mf}}^{(K)} = \sum_i \omega_i(|m_i^{(K)}|^2 - |m_i^{\text{ex}}|^2)$, yielding the stated bounds. $\square$

For a computer-assisted upper enclosure rather than numerical quadrature, the time integrals in $R(t)$ and $W(t)$ are evaluated with validated upper bounds and explicit time-discretization residuals.

---

## 4. Analytically soluble conserved-source sanity check

As an analytic baseline test of the overlap accounting (not a dynamical charged-matter simulation), take a single forced mode with a conserved source having two equiprobable eigenvalues whose rotating-frame integrated displacements are $-3 \pm i$ and initial amplitude $\alpha(0) = 4$. Each conditional state is coherent, giving mean-field energy drop $16 - 1 = 15$ while the final total photon count in that same mode is $2$ ($1$ coherent + $1$ connected). Part 1 of `check.py` confirms reconstruction in the residual basis for $K \in \{2,4,8,12,16\}$ (error shrinking to $3.87\times 10^{-14}$) and checks projected constant-force dynamics for $K \in \{3,7,12\}$.

---

## 5. Worked example with dynamical charged Dirac matter and scaling study

To exercise genuine dynamical current coupling, pair creation, Coulomb interaction, appreciable laser depletion, and overlapping connected radiation — and to measure quantitatively how both cost and certificate bounds scale with matter basis size $N_f$, radiation mode count $M$, and cutoff $K$ — we construct a finite-regulator Coulomb-gauge Dirac model (implemented in Part 2 of `check.py`, exact outputs in `check_output.txt`).

### 5.1 Model definition

Consider $N_f$ discrete longitudinal momentum modes $k_p = \Delta k\big(p - \frac{N_f - 1}{2}\big)$ ($p = 0,\ldots,N_f-1$) with mass $m = 0.5$, $\Delta k = 0.35$, and dispersion $E_p = \sqrt{m^2 + k_p^2}$. In a reduced two-component Dirac spinor representation $h_D(k_p) = m\sigma_z + k_p\sigma_x$ with exact positive- and negative-energy spinors $u_p, v_p$, expand $\psi_p = u_p c_p + v_p d_p^\dagger$ over electron ($c_p$) and positron ($d_p$) operators with the Dirac sea filled, restricted to the strictly conserved charge-neutral sector $Q = \sum_{p=0}^{N_f-1}(c_p^\dagger c_p - d_p^\dagger d_p) = 0$ of dimension
$$d_f(N_f) = \binom{2N_f}{N_f} \in \{2, 6, 20, 70\} \quad (N_f = 1, 2, 3, 4).$$
The matter Hamiltonian includes both Dirac kinetic energy and a projected instantaneous Coulomb interaction ($g_C = 0.15$):
$$H_f = \sum_{p=0}^{N_f-1} E_p(c_p^\dagger c_p + d_p^\dagger d_p) + g_C \sum_{\ell=1}^{N_f-1} \frac{1}{\ell^2}\,\rho_\ell^\dagger \rho_\ell, \qquad \rho_\ell := \sum_{p=0}^{N_f-1-\ell} \psi_{p+\ell}^\dagger \psi_p.$$
We couple the fermions to $M$ transverse radiation modes in the overlapping frequency band $\omega_i = 1.05 + 0.08(i-1)$ ($i = 1,\ldots,M$) via the transverse Dirac current operator ($\alpha_\perp = \sigma_y$, coupling $g = 0.35$, recoil parameter $\eta = 0.25$):
$$J_i = -\frac{g}{\sqrt{2\omega_i}} \sum_{p=0}^{N_f-1} \Big(c_i\,\psi_p^\dagger \sigma_y \psi_p + \eta_i\,\mathbb{1}_{p+1<N_f}\,\psi_{p+1}^\dagger \sigma_y \psi_p\Big),$$
with $(c_1, \eta_1) = (1.0, 0.25)$ for the driven laser mode and $(c_i, \eta_i) = (0.45, 0.175)$ for overlapping sideband modes $i \ge 2$. Notice that for $N_f \ge 2$, the momentum-transfer recoil term makes $J_i \neq J_i^\dagger$ (genuinely non-Hermitian traveling-wave coupling) and activates both interband pair creation/annihilation ($c_q^\dagger d_p^\dagger, d_q c_p$) and intraband scattering ($c_q^\dagger c_p, d_p^\dagger d_q$).

At $t = 0$, the system starts in the Dirac vacuum $|0\rangle_f$ illuminated by a coherent laser pulse in mode 1 with $\alpha_1(0) = 3.0$ ($9$ initial photons, $E_{\text{mf}}(0) = \omega_1|\alpha_1(0)|^2 = 9.45$) and $\alpha_{i>1}(0) = 0$, evolved to $T = 4.0$ by 4th-order Runge–Kutta (RK4).

### 5.2 Single-mode verification against exact undisplaced evolution ($N_f = 2$, $d_f = 6$, $M = 1$)

For $N_f = 2, M = 1$, we compute the exact time-independent undisplaced evolution $\Psi_{\text{ex}}(T) = e^{-iHT}(|0\rangle_f \otimes |\alpha_1(0)\rangle)$ at raw Fock cutoff $N_{\text{raw}} = 80$ (dimension $486$; top-shell weight $6.62\times 10^{-35}$):
$$m_1^{\text{ex}} = -1.15885656 + 2.34984024i, \qquad \mathcal{N}_1^{\text{ex}} = 7.71629838, \qquad n_{\text{conn},1}^{\text{ex}} = 0.85160070,$$
$$\Delta E_{\text{mf}}^{\text{ex}} = 2.24206744 \quad (\mathbf{23.73\%}\text{ laser depletion}).$$
Thus nearly a quarter of the initial laser energy is depleted into dynamical $e^- e^+$ pairs, Coulomb interaction energy, and $0.8516$ connected non-classical photons emitted into the **exact same laser mode**. Along the displaced evolution (`nsteps = 1600`; step-halving check against `800` at $K=16$ gives $|\Delta\mathcal{N}_1| = 1.60\times 10^{-8}$, $|\Delta(\Delta E_{\text{mf}})| = 1.98\times 10^{-8}$), the squared current-fluctuation norm varies over $\sum_i \|B_i(t)\|^2 \in [0.2333, 0.6738]$ with $\int_0^4 (\sum_i\|B_i\|^2)^{1/2}\,dt = 2.7006$. Comparing against both the simultaneous prescribed-frame reference ($K_{\text{ref}} = 26$) and the exact undisplaced evolution confirms every certificate bound:

| $K$ | $\dim$ | $R(T)$ | $\|e(T)\|$ | $W(T)$ | $\|\sqrt{N+1}\,e\|$ | $\text{err}_{\mathcal{N}_1}$ | $\text{bnd}_{\mathcal{N}_1}$ | $\text{err}_{\Delta E_{\text{mf}}}$ | $\text{bnd}_{\Delta E_{\text{mf}}}$ | $E_{\text{bal}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 30 | $3.12\times 10^{-1}$ | $1.49\times 10^{-1}$ | $9.89\times 10^{-1}$ | $3.36\times 10^{-1}$ | $4.96\times 10^{-2}$ | $9.41$ | $9.62\times 10^{-2}$ | $8.72$ | $8.16\times 10^{-2}$ |
| 6 | 42 | $8.86\times 10^{-2}$ | $2.34\times 10^{-2}$ | $3.18\times 10^{-1}$ | $5.45\times 10^{-2}$ | $2.77\times 10^{-3}$ | $2.78$ | $9.92\times 10^{-4}$ | $2.37$ | $2.72\times 10^{-4}$ |
| 8 | 54 | $2.12\times 10^{-2}$ | $4.95\times 10^{-3}$ | $8.34\times 10^{-2}$ | $1.34\times 10^{-2}$ | $4.33\times 10^{-4}$ | $7.01\times 10^{-1}$ | $1.35\times 10^{-4}$ | $5.78\times 10^{-1}$ | $2.18\times 10^{-4}$ |
| 10 | 66 | $4.65\times 10^{-3}$ | $7.40\times 10^{-4}$ | $1.95\times 10^{-2}$ | $2.19\times 10^{-3}$ | $1.72\times 10^{-5}$ | $1.61\times 10^{-1}$ | $1.73\times 10^{-6}$ | $1.31\times 10^{-1}$ | $5.74\times 10^{-6}$ |
| 12 | 78 | $8.14\times 10^{-4}$ | $9.68\times 10^{-5}$ | $3.62\times 10^{-3}$ | $3.13\times 10^{-4}$ | $5.21\times 10^{-7}$ | $2.96\times 10^{-2}$ | $6.31\times 10^{-10}$ | $2.40\times 10^{-2}$ | $1.38\times 10^{-7}$ |
| 16 | 102 | $1.61\times 10^{-5}$ | $9.83\times 10^{-7}$ | $7.90\times 10^{-5}$ | $3.66\times 10^{-6}$ | $9.14\times 10^{-10}$ | $6.38\times 10^{-4}$ | $1.40\times 10^{-9}$ | $5.17\times 10^{-4}$ | $1.43\times 10^{-9}$ |

### 5.3 Two-mode overlapping radiation ($N_f = 2$, $d_f = 6$, $M = 2$, $\omega = [1.05, 1.13]$)

Adding a second overlapping band mode ($\omega_2 = 1.13$, initially empty) produces simultaneous laser depletion ($\Delta E_{\text{mf}} = 2.3152$, $\mathcal{N}_1 = 7.6260$ with $n_{\text{conn},1} = 0.8586$) and sideband emission into mode 2 ($\mathcal{N}_2 = 0.1841$, split into coherent $|m_2|^2 = 0.0257$ and connected $n_{\text{conn},2} = 0.1583$), with $\max_t \sum_{i=1}^2 \|B_i\|^2 = 0.7948$. Every per-mode bound holds against the $K_{\text{ref}} = 16$ reference (`check_output.txt`, Part 2B):

| $K$ | $\dim$ | $R(T)$ | $\|e(T)\|$ | $W(T)$ | $\text{err}_{\mathcal{N}_1} \le \text{bnd}_{\mathcal{N}_1}$ | $\text{err}_{\mathcal{N}_2} \le \text{bnd}_{\mathcal{N}_2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 90 | $3.78\times 10^{-1}$ | $1.82\times 10^{-1}$ | $1.23$ | $3.07\times 10^{-2} \le 11.9$ | $8.67\times 10^{-3} \le 2.90$ |
| 6 | 168 | $1.21\times 10^{-1}$ | $3.61\times 10^{-2}$ | $4.46\times 10^{-1}$ | $8.06\times 10^{-3} \le 3.92$ | $6.12\times 10^{-4} \le 7.10\times 10^{-1}$ |
| 8 | 270 | $3.40\times 10^{-2}$ | $8.77\times 10^{-3}$ | $1.36\times 10^{-1}$ | $1.15\times 10^{-3} \le 1.14$ | $6.55\times 10^{-5} \le 1.75\times 10^{-1}$ |
| 10 | 396 | $8.50\times 10^{-3}$ | $1.57\times 10^{-3}$ | $3.61\times 10^{-2}$ | $6.43\times 10^{-5} \le 2.97\times 10^{-1}$ | $4.88\times 10^{-6} \le 4.27\times 10^{-2}$ |
| 12 | 546 | $1.73\times 10^{-3}$ | $2.43\times 10^{-4}$ | $7.76\times 10^{-3}$ | $2.55\times 10^{-6} \le 6.31\times 10^{-2}$ | $2.23\times 10^{-7} \le 8.95\times 10^{-3}$ |

### 5.4 Cost and certificate-bound scaling with matter basis $N_f$ and mode count $M$

**Matter-basis scaling ($M = 1$, $K = 12$ fixed, $N_f = 1,\ldots,4$):**

| $N_f$ | $d_f = \binom{2N_f}{N_f}$ | $\dim$ | Matvec work/step | Runtime | $\Delta E_{\text{mf}}$ (depletion) | $n_{\text{conn},1}$ | $\max_t\sum_i\|B_i\|^2$ | $R(T)$ | $W(T)$ | $\text{bnd}_{\mathcal{N}_1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 26 | 592 | 0.295 s | 1.1781 (12.5%) | 0.3615 | 0.1702 | $7.35\times 10^{-7}$ | $3.01\times 10^{-6}$ | $2.30\times 10^{-5}$ |
| 2 | 6 | 78 | 5,328 | 0.302 s | 2.2421 (23.7%) | 0.8516 | 0.6738 | $8.14\times 10^{-4}$ | $3.62\times 10^{-3}$ | $2.96\times 10^{-2}$ |
| 3 | 20 | 260 | 59,200 | 0.354 s | 3.3021 (34.9%) | 1.4990 | 1.5465 | $1.50\times 10^{-2}$ | $7.17\times 10^{-2}$ | $6.17\times 10^{-1}$ |
| 4 | 70 | 910 | 725,200 | 1.366 s | 4.0974 (43.4%) | 2.1835 | 2.8213 | $4.98\times 10^{-2}$ | $2.45\times 10^{-1}$ | $2.23$ |

**Radiation-mode scaling ($N_f = 2$, $d_f = 6$, $K = 8$ fixed, $M = 1,\ldots,4$):**

| $M$ | $\binom{M+K}{K}$ | $\dim$ | Matvec work/step | Runtime | $\Delta E_{\text{mf}}$ | $\sum_i n_{\text{conn},i}$ | $\max_t\sum_i\|B_i\|^2$ | $R(T)$ | $W(T)$ | $\text{bnd}_{\mathcal{N}_1}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 9 | 54 | 3,600 | 0.264 s | 2.2422 | 0.8513 | 0.6738 | $2.12\times 10^{-2}$ | $8.34\times 10^{-2}$ | $7.01\times 10^{-1}$ |
| 2 | 45 | 270 | 27,216 | 0.594 s | 2.3157 | 1.0162 | 0.7948 | $3.40\times 10^{-2}$ | $1.36\times 10^{-1}$ | $1.14$ |
| 3 | 165 | 990 | 127,440 | 1.574 s | 2.3781 | 1.1539 | 0.9065 | $4.72\times 10^{-2}$ | $1.92\times 10^{-1}$ | $1.61$ |
| 4 | 495 | 2,970 | 451,440 | 4.921 s | 2.4254 | 1.2651 | 1.0102 | $6.01\times 10^{-2}$ | $2.48\times 10^{-1}$ | $2.08$ |

**Key scaling conclusions:**
1. **Exponential matter-sector growth and current-norm amplification:** Growing $N_f$ from $1$ to $4$ increases the matter Hilbert space exponentially ($d_f = \binom{2N_f}{N_f}: 2 \to 70$), increases $\max_t\sum_i\|B_i\|^2$ nearly quadratically ($0.17 \to 2.82$, since $\|J_1\|_{\text{op}}$ grows linearly with coherently active fermion modes), drives stronger depletion ($12.5\% \to 43.4\%$) and connected photon production ($0.36 \to 2.18$), and causes the fixed-$K$ certificate $W(T)$ to grow by five orders of magnitude ($3.0\times 10^{-6} \to 0.245$), necessitating larger $K$ as $N_f$ increases.
2. **Combinatorial multi-mode growth:** Growing $M$ from $1$ to $4$ at fixed $K = 8$ expands the photon basis combinatorially as $\binom{M+K}{K}$ ($9 \to 495$; total dimension $54 \to 2{,}970$; matvec work/step $125\times$), while $\max_t\sum_i\|B_i\|^2$ grows linearly ($0.67 \to 1.01$) and $R, W$ grow nearly three-fold at fixed $K$.
3. **Scope of the result:** The displaced-frame scheme + a posteriori certificate provides a rigorous, verifiable, overlap-safe framework for finite-regulator strong-field QED problems with moderate residual photon occupation and matter dimension, while quantitatively delineating the exact scaling barriers that leave full continuum many-body strong-field QED cascades an open problem.
