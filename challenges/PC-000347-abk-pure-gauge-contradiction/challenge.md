# [Challenge] PC-347: Requiring operator reduction to M_ABK whenever E = 0 and B = 0 directly contradicts U(1) gauge invariance on pure gauges

### Problem

PC-347

### Challenge type

Statement is ambiguous or differs from its source

### Description

`PC-347` (*A gauge-invariant extension of the quantum arrival-time observable*) asks to:

> *"Construct a family of positive arrival-time POVMs on $\mathbb{R} \cup \{\infty\}$ (or $[0, \infty) \cup \{\infty\}$, allowing a non-detection atom $P(\infty)$ when the particle never reaches the detector) for a spinless charged particle in smooth electromagnetic potentials $(V, A)$ that is **strictly $U(1)$ gauge-invariant**, covariant under the interacting minimally coupled unitary time evolution (for static fields, time-translation covariant), agrees with the asymptotic quantum-flux distribution in the far-field scattering regime, **and reduces to the standard ABK POVM whenever $E = 0$ and $B = 0$—or prove a no-go theorem obstructing such a POVM extension.**"*

Taken literally at the operator level (as written: *"reduces to the standard ABK POVM whenever $E = 0$ and $B = 0$"*), these two requirements are **immediately self-contradictory even at zero electromagnetic field**, yielding a trivial three-line no-go theorem that bypasses the intended physical problem:

1. **Pure gauges satisfy $E = 0$ and $B = 0$ identically:** For any smooth static pure-gauge potential $(V, A) = (0, \nabla\lambda)$ (which the preceding sentence of `PC-347` itself highlights via Das & Nöth, `arXiv:2102.02661`), the physical fields vanish identically: $E = -\nabla V - \partial_t A = 0$ and $B = \nabla \times A = 0$.
2. **Immediate algebraic contradiction:** Let $M_{(V,A)}$ denote the arrival-time POVM assigned to potentials $(V, A)$, and let $U_\lambda := e^{iq\lambda/\hbar}$ denote the unitary $U(1)$ gauge transformation.
   - Strict $U(1)$ gauge invariance of probabilities $\langle U_\lambda \psi | M_{(V - \partial_t\lambda, A + \nabla\lambda)}(\Delta) | U_\lambda \psi \rangle = \langle \psi | M_{(V,A)}(\Delta) | \psi \rangle$ for all $\psi \in L^2(\mathbb{R}^3)$ is equivalent to operator covariance:
     $$M_{(0, \nabla\lambda)}(\Delta) = U_\lambda M_{(0,0)}(\Delta) U_\lambda^\dagger.$$
   - Literally reducing to the fixed operator $M_{\mathrm{ABK}}$ whenever $E = 0$ and $B = 0$ forces
     $$M_{(0, \nabla\lambda)}(\Delta) = M_{\mathrm{ABK}}(\Delta) = M_{(0,0)}(\Delta) \qquad \forall \lambda \in C^\infty(\mathbb{R}^3).$$
   - Combining the two equations forces $U_\lambda M_{\mathrm{ABK}}(\Delta) U_\lambda^\dagger = M_{\mathrm{ABK}}(\Delta)$ for every smooth $\lambda$, i.e., $M_{\mathrm{ABK}}(\Delta)$ must commute with every position-space multiplication operator $e^{iq\lambda(\mathbf{x})/\hbar}$—which is blatantly false.
3. **Explicit counterexamples (in units $\hbar = m = q = 1$):**
   - *Linear pure gauge $\lambda(z) = -p_0 z$ ($A = -p_0 \hat{z}$, $V = 0$, $E = B = 0$):* $U_\lambda = e^{-i p_0 z}$ shifts canonical momentum $p_z \mapsto p_z - p_0$. Take a smooth normalized right-moving wavepacket $\psi_0$ supported strictly on $p_z \in [1, 2]$ arriving at $z = L = 10$, and set $p_0 = 3$ so $U_\lambda \psi_0$ is supported strictly on $p_z \in [-2, -1]$. Under the fixed operator $M_{\mathrm{ABK}}$ (`arXiv:2102.02661`, Eq. (5)), the right-moving Kijowski branch probability drops from $1$ ($0.999958$ numerically on $[-25, 25]$) to **identically $0$**, and even for the full two-sided symmetric ABK POVM $\Pi_{\mathrm{AB}} = \Pi_{\mathrm{AB}}^+ + \Pi_{\mathrm{AB}}^-$, the arrival probability on $[0, \infty)$ drops from $0.998493$ to $0.001498$ (maximum density discrepancy $0.156013$).
   - *Quadratic pure gauge $\lambda(z) = -\eta z^2/2$ ($B_0 = 0$, $E = B = 0$, cf. `arXiv:2102.02661`, Eq. (30)):* On the unit Gaussian packet $\psi_0(z) = \pi^{-1/4} e^{-z^2/2}$ at $L = 5$, applying the fixed operator $M_{\mathrm{ABK}}$ to $\psi_0' = e^{-i\eta z^2/2}\psi_0$ gives a total-variation distance of $0.117056$ on $[-20, 20]$ between $\eta = 0$ and $\eta = 1$.

By contrast, in Das & Nöth (`arXiv:2102.02661`, Sec. III, p. 6), the physical requirement for $E = B = 0$ is that the *arrival-time probability distribution* reduces to $\Pi_{\mathrm{Kij}}$ (which holds when $M_{(0,0)} = M_{\mathrm{ABK}}$ and every pure gauge $(-\partial_t\lambda, \nabla\lambda)$ uses the gauge-covariant pullback $M_{(-\partial_t\lambda, \nabla\lambda)} = U_\lambda M_{\mathrm{ABK}} U_\lambda^\dagger$). Indeed, accepted community solution `#72` had to interpret the condition in precisely this gauge-covariant way (*"reduce exactly to the free Aharonov–Bohm–Kijowski law for every pure gauge"*).

#### Minimal replacement wording

Replace the final clause of `statement`:

> *"...and reduces to the standard ABK POVM whenever $E = 0$ and $B = 0$—or prove a no-go theorem obstructing such a POVM extension."*

with:

> *"...and reduces to the standard ABK POVM in the zero-potential gauge $(V, A) = (0, 0)$ (and hence, by $U(1)$ gauge covariance $M_{(-\partial_t\lambda, \nabla\lambda)} = e^{iq\lambda/\hbar} M_{\mathrm{ABK}} e^{-iq\lambda/\hbar}$, reproduces the standard ABK arrival-time probability distribution on gauge-transformed states for every pure-gauge potential with $E = 0$ and $B = 0$)—or prove a no-go theorem obstructing such a POVM extension."*

#### Unaffected scope

Accepted solution `#72` (`Audited`, Grade B) already formulated its pure-gauge condition at the probability-law / gauge-covariant pullback level (*"reduce exactly to the free Aharonov–Bohm–Kijowski law for every pure gauge"*); its result and contributor credit remain completely unaffected.

### Evidence and references

1. **Primary source (posed):** S. Das and M. Nöth, *"Times of Arrival and Gauge Invariance"*, *Proc. R. Soc. A* **477**, 20210101 (2021), [arXiv:2102.02661](https://arxiv.org/abs/2102.02661) (Sec. II Eq. (5) for the ABK arrival-time distribution $\Pi_{\mathrm{AB}}(\tau)$; Sec. III Eqs. (29)–(39) and p. 6 for the pure-gauge $B_0 = 0$, $A' = -\nabla(\eta z^2/2)$ gauge-dependence demonstration).
2. **Accepted solution confirming the intended gauge-covariant reading:** Physics Commons issue [#72](https://github.com/OpenRSI-Foundation/physics-commons/issues/72) (`Audited`, Grade B, stating *"reduce exactly to the free Aharonov–Bohm–Kijowski law for every pure gauge"* rather than operator equality to $M_{\mathrm{ABK}}$ for all pure gauges).
3. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json`, entry `PC-000347`.
4. **Standalone reproduction (`verify.py`):** Evaluates Eq. (5) of `arXiv:2102.02661` directly for both the linear pure gauge $\lambda(z) = -3z$ (right-branch probability drops from $0.999958$ to $0.000000$; two-sided $[0, \infty)$ probability drops from $0.998493$ to $0.001498$) and Das & Nöth's quadratic pure gauge $\lambda(z) = -\eta z^2/2$ ($\mathrm{TV}(\eta=0, \eta=1) = 0.117056$ on $[-20, 20]$).

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/72 (preserved in full; already satisfies the corrected gauge-covariant pure-gauge reduction)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-000347`
- **status:** `open`
- **statement:** *"For a free nonrelativistic spinless particle of mass m moving toward a planar detector surface (say z = L), the Aharonov–Bohm–Kijowski (ABK) positive operator-valued measure (POVM) defines an intrinsic arrival-time probability density Pi_ABK(tau; psi_0) covariant under free time translations and symmetries. When external electromagnetic potentials (V, A) enter the minimally coupled Schrodinger equation (i hbar d_t - q V) psi = (1/(2m))(-i hbar grad - q A)^2 psi, the natural 'standard' generalization of the ABK distribution breaks local U(1) gauge invariance psi -> exp(i q lambda / hbar) psi, A -> A + grad lambda, V -> V - d_t lambda (as Das and Noth demonstrate explicitly for a uniform magnetic field, and even for pure-gauge zero-field potentials A = grad lambda, V = -d_t lambda). Construct a family of positive arrival-time POVMs on R union {infty} (or [0, infty) union {infty}, allowing a non-detection atom P(infty) when the particle never reaches the detector) for a spinless charged particle in smooth electromagnetic potentials (V, A) that is strictly U(1) gauge-invariant, covariant under the interacting minimally coupled unitary time evolution (for static fields, time-translation covariant), agrees with the asymptotic quantum-flux distribution in the far-field scattering regime, and reduces to the standard ABK POVM whenever E = 0 and B = 0—or prove a no-go theorem obstructing such a POVM extension."*
