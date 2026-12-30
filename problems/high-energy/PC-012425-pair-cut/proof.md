# Formal real-momentum Hamiltonian quantization framework retaining both crossed four-body cuts

## Scope and claim status

**Claim status: Partial result (formal Hamiltonian construction).** This note constructs a formal real-momentum time-ordered Hamiltonian quantization framework and continuum scattering map that retain both crossed four-body cuts explicitly before finite-volume elimination, avoiding on-shell complex-momentum projection across a pairwise left-hand cut. It also specifies an illustrative minimal finite-parameter ansatz for the short-range kernels $U_L$ in maximal-isospin $N\pi\pi$ ($I=5/2$) together with the formal four-stage workflow mapping finite-volume energy levels to infinite-volume amplitudes via $T = U + U G_0 T$, and checks the underlying algebraic block identities on a collinear scalar toy section.

**What has NOT been performed here and remains open:** No concrete numerical lattice-QCD $N\pi\pi$ spectrum fit has been performed; the coupled continuum three-/four-body Faddeev/Alt–Grassberger–Sandhas (AGS) integral equation $T = U + U G_0 T$ has **not** been solved numerically for physical spin-$1/2$ Dirac $N\pi\pi$ scattering amplitudes across the left-hand cut; numerical UV-cutoff stability across multiple regulator scales $\Lambda$ has not been demonstrated for the relativistic $N\pi\pi$ system; and no scheme-independent conversion to conventional on-shell relativistic field theory (RFT) $K$-matrices ($K_2, K_{\mathrm{df},3}$) is provided. The construction trades on-shell parametrization for a larger, off-energy-shell, regulator-dependent system of matched kernels. Accordingly, this work is a **formal Hamiltonian construction** rather than a completed end-to-end solution of the $N\pi\pi$ lattice extraction problem.

## Assumptions and precision

Work in a local, massive, relativistic hadronic effective field theory (EFT) with stable external particles. As usual in a field-theoretic derivation, impose a common smooth UV regulator $f_\Lambda$, include the counterterms of the theory, and interpret diagrammatic identities to all orders, or at the order of matching. A smooth rapidly decreasing regulator is convenient. Restrict to an energy interval in a fixed total momentum $\mathbf P$ and quantum-number sector strictly below the first *omitted* multi-particle threshold, with a positive margin $\delta > 0$. For maximal-isospin $N\pi\pi$ ($I=5/2$), one may take center-of-mass energies from the $N\pi\pi$ threshold $M+2m$ up to strictly below the $N\pi\pi\pi$ threshold $M+3m$ while retaining the four-body sector $N\pi\pi\pi$ (and $NN\bar N\pi$) explicitly, so that the first omitted threshold is the five-body state $N\pi\pi\pi\pi$ at $M+4m$. Include every other channel open or nearly open in the target energy window (for example, $N\pi$ — and $N$ for $I=1/2$ — in lower-isospin $N\pi\pi$ sectors). Two-body or elementary poles need no assumption of absence in a retained space; if a separate pole appears in an eliminated resolvent, either keep it explicitly or promote that block to the retained space.

Two distinct statements will be useful.

1. The finite-volume block and inverse identities below are exact at fixed regulator whenever the indicated inverses exist, including in nonperturbative Hamiltonian implementations.
2. Replacing high-channel kernels by volume-independent ones is justified order by order up to errors decreasing faster than every inverse power of $L$ (exponentially in $L$ for an analytic strip regulator and gapped analytic integrands). No convergence of a strong-coupling expansion is presumed. One may keep the high-channel sums for the exact regulated finite-volume version.

The input to fit can thus be smooth off-energy-shell kernels in a fixed regulator scheme or the bare couplings and counterterms of the regulated hadron EFT. It is not necessary that an arbitrary list of such kernels arise from a local theory, provided matched kernels retaining spectator Kronecker deltas and induced many-body interactions are used. Finite energy-level data cannot fix arbitrary functions uniquely, so any practical extraction requires a finite-parameter truncation of $U_L$ as illustrated below.

## Real-momentum cut rule

Use time-ordered perturbation theory (TOPT), or the corresponding regulated Hamiltonian $H = H_0 + V$. Subtract the vacuum energy and work with an exact empty vacuum in the effective variables. Perturbatively, normal order and remove pure creation and pure annihilation terms at successive orders by a unitary transformation: for a pure creation monomial $C$ with coefficient $v$, use the anti-Hermitian generator $(v C - \bar v C^\dagger)/\sum_i \omega_i$ in $H \mapsto e^S H e^{-S}$. Its commutator with $H_0$ cancels the offending pair of terms, and all energy divisors $\sum_i \omega_i$ are bounded away from zero by particle masses. Retain all induced interactions — in particular the mixed cubic vertices for single-particle emission/absorption and pair creation/annihilation from one pion. This convention avoids volume-extensive vacuum subgraphs when projecting by particle number. The same transformation is applied in both finite and infinite volumes; smooth massive kernels preserve rapid spatial decay at each fixed order. Equivalently, use vacuum-subtracted connected perturbation theory while keeping spectator factors explicit.

Use orthonormal box occupation states and all real three-momenta $\mathbf p = 2\pi\mathbf n/L$ ($\mathbf n \in \mathbb Z^3$). A normalized external field at a vertex contributes $1/\sqrt{2\omega L^3}$ and a spatial integral contributes $L^3$ times a momentum-conserving Kronecker delta. Include the usual spinors, statistical signs, occupation factors, and instantaneous interactions as appropriate. The free cut energy of an intermediate state $\alpha$ is
\[
 d_\alpha = \sum_{j\in\alpha} \sqrt{m_j^2 + \mathbf p_j^2}, \qquad \sum_{j\in\alpha}\mathbf p_j = \mathbf P .
\]
All momenta in a cut are real; there is no on-shell constraint $E = d_\alpha$. Let $C$ denote the orthogonal projection onto the retained Fock-space cut states and $Q = 1 - C$ its orthogonal complement. In the general $N\pi\pi$ setting, $C$ retains the allowed lower-multiplicity channels (absent for $I=5/2$; $N\pi$ for $I=3/2$; $N$ and $N\pi$ for $I=1/2$), the three-body $N\pi\pi$ states, and the four-body states $N\pi\pi\pi$ and $NN\bar N\pi$. Internal quantum numbers or cubic-box irreducible representations $\Gamma$ can be projected after forming $C$. The complementary resolvent and the retained short-range kernel are
\[
 R_Q(z) = (z - Q H Q)^{-1}_Q, \qquad U_L(z) = C V C + C V Q\, R_Q(z)\, Q V C.
\]
Here and below, the subscript on an inverse specifies its subspace. This gives an explicit cutting prescription: between successive retained $C$-cuts, sum every string of vertices separated exclusively by $Q$-cuts, with factors $1/(z - d_\alpha)$ on intervening $Q$-cuts. This includes disconnected spectator Kronecker deltas, one-body self-energy insertions, and UV counterterms. A connected diagram passing through a retained four-body cut is never also added to the short-range three-body block $U_{33,L}$.

Write $D = C H_0 C$ and $G_{0,L}(z) = (z - D)^{-1}_C$. The finite-volume quantization condition and projected interacting resolvent are
\[
 \boxed{\quad \det_C[E - D - U_L(E)] = 0, \qquad C(z - H)^{-1} C = [z - D - U_L(z)]^{-1}_C .\quad} \tag{1}
\]
Away from free box energies ($E \neq d_\alpha$ for all $\alpha \in C$), factoring out $\det_C(E - D)$ yields the equivalent Lippmann–Schwinger determinant form
\[
 \det_C\big[1 - U_L(E)\,G_{0,L}(E)\big] = 0. \tag{1'}
\]
For infinite-dimensional spaces, interpret (1) as the existence of a nontrivial zero mode, or regulate by finite momentum sections $|\mathbf p_j| \le p_{\max}$ ($p_{\max} \gg \Lambda$) and take the limit. To prove (1), solve the $Q$-row of the eigenvalue equation as $Q\psi = R_Q Q V C\psi$ and substitute into the $C$-row; the same elimination with an arbitrary source in $C$ proves the resolvent formula. In finite sections, $\det(E - H) = \det_Q(E - Q H Q)\det_C[E - D - U_L(E)]$; at zeros of $\det_Q(E - Q H Q)$, retain the coupled system or promote the responsible state into $C$.

Why can $U_L(E)$ be replaced by its volume-independent continuum counterpart $U(E)$ at fixed order? After factoring out all momentum-conserving Kronecker deltas, every loop inside a kernel string contains only $Q$-cut denominators $z - d_\alpha$. For real external momenta in $C$ and energies strictly below the first omitted threshold, every intermediate $d_\alpha$ in $Q$ is bounded below by the boosted omitted threshold (by the mass-shell triangle inequality). Because no analytic continuation to complex pair momenta has been performed, every $Q$-cut denominator remains bounded away from zero across all real loop momenta. With the smooth UV regulator $f_\Lambda$, the loop integrands have integrable derivatives of all orders; Poisson summation and repeated integration by parts show that replacing each independent loop sum by an integral introduces errors decaying faster than any inverse power of $L$ (exponentially for an analytic strip regulator). Dependent spectator Kronecker deltas remain exact identities, and vacuum dressing removes independent vacuum delta functions. This volume-independence estimate applies to the kernels $U_L$ *before* inversion; near poles one applies (1) itself rather than expanding the inverse.

Now split $C = A + B$, where $A$ comprises the three-body (and any open lower-multiplicity) channels and $B$ is the retained four-body block. Away from poles of $(E - D_B - U_{BB,L})^{-1}_B$, Schur-complement elimination gives the smaller quantization condition
\[
 U_{A,L}^{\mathrm{eff}}(z) = U_{AA,L}(z) + U_{AB,L}(z)\,[z - D_B - U_{BB,L}(z)]^{-1}_B\,U_{BA,L}(z),
 \qquad \det_A\big[E - D_A - U_{A,L}^{\mathrm{eff}}(E)\big] = 0. \tag{2}
\]
Crucially, the four-body inverse $[z - D_B - U_{BB,L}(z)]^{-1}_B$ is a **finite-volume box inverse**. Its discrete momentum sums, the box evaluation of its end vertices $U_{AB,L}, U_{BA,L}$, and its iterations with three-body cuts specify all exchange volume dependence explicitly. If $z - D_B - U_{BB,L}(z)$ becomes singular, return to the coupled form (1) (or multiply by $\det_B[z - D_B - U_{BB,L}(z)]$ before taking a limit). Because every retained state is cut explicitly, each time-ordered diagram has a unique partition into $U$-blocks and $C$-cuts, so neither exchange rescattering nor overlapping connected four-body excursions are silently misclassified as smooth on-shell pair amplitudes.

## Explicit crossed contribution

To exhibit what (2) retains, first take a complex scalar nucleon $N$ of mass $M$ and real scalar pion $\pi$ of mass $m$ with Hamiltonian vertex $g N^\dagger N \pi$. Fix a pion spectator $\mathbf k$, initial and final active pion momenta $\mathbf p, \mathbf p'$, and write
\[
 \mathbf a = \mathbf P - \mathbf k - \mathbf p, \quad
 \mathbf b = \mathbf P - \mathbf k - \mathbf p', \quad
 \mathbf r = \mathbf a - \mathbf p' = \mathbf b - \mathbf p, \quad
 W = z - \omega_k,
\]
with $e_{\mathbf q} = \sqrt{M^2 + \mathbf q^2}$ and $\omega_{\mathbf q} = \sqrt{m^2 + \mathbf q^2}$. Suppressing the spectator Kronecker delta, the contribution of $U_{AB,L}(z - D_B)^{-1}_B U_{BA,L}$ for this assignment with distinct pion occupations is
\[
 \frac{g^2}{L^3\sqrt{(2e_a)(2e_b)(2\omega_p)(2\omega_{p'})}}
 \frac{1}{2e_r}
 \left[
 \frac{1}{W - \omega_p - \omega_{p'} - e_r}
 + \frac{1}{W - e_a - e_b - e_r}
 \right]. \tag{3}
\]
Sum over Bose-symmetrized assignments, or work directly in the occupation basis. The first term has intermediate four-body state $N(\mathbf r)\pi(\mathbf p)\pi(\mathbf p')\pi(\mathbf k)$ (the spectator, both active pions, and the exchanged nucleon). The second term is the reversed time ordering (Z-graph) with intermediate state $N(\mathbf a)N(\mathbf b)\bar N(-\mathbf r)\pi(\mathbf k)$, in which the initial pion creates the final nucleon and an antinucleon of momentum $-\mathbf r$ while the initial nucleon and spectator persist. Direct $s$-channel propagation proceeds through $N\pi$ (when allowed by isospin) and is distinct.

For on-shell external particles, $W = e_a + \omega_p = e_b + \omega_{p'}$. Setting $r^0 = e_a - \omega_{p'}$, the two terms including $1/(2e_r)$ combine identically into the covariant propagator:
\[
 \frac{1}{2e_r}\left(\frac{1}{r^0 - e_r} - \frac{1}{r^0 + e_r}\right) = \frac{1}{(r^0)^2 - e_r^2}.
\]
The causal $i0$ prescription follows by evaluating both time orderings at $z = E + i0$. For a physical Dirac nucleon with metric $(+---)$, the covariant propagator decomposes identically as
\[
 \frac{\not r + M}{r^2 - M^2 + i0}
 = \frac{1}{2e_r}
 \left[
 \frac{\sum_s u_s(\mathbf r)\bar u_s(\mathbf r)}{r^0 - e_r + i0}
 + \frac{\sum_s v_s(-\mathbf r)\bar v_s(-\mathbf r)}{r^0 + e_r - i0}
 \right],
\]
where $\sum_s u_s(\mathbf r)\bar u_s(\mathbf r) = e_r\gamma^0 - \mathbf r\cdot\boldsymbol\gamma + M$ and $\sum_s v_s(-\mathbf r)\bar v_s(-\mathbf r) = e_r\gamma^0 + \mathbf r\cdot\boldsymbol\gamma - M$. The fermion exchange minus sign converts $1/(r^0 + e_r - i0) = -1/(-r^0 - e_r + i0)$ into the second TOPT denominator $1/(W - e_a - e_b - e_r + i0)$. Sandwiching these residue matrices between the two pion–nucleon vertices with their isospin matrices gives the exact Dirac crossed exchange; any polynomial remainders from energy-dependent derivative vertices after pole division belong to the short-range $3\to 3$ contact block $U_{33,L}$. Neither spin nor isospin alters the location of the pole whenever its residue is nonzero.

## Recovering and crossing the pair cut

For the on-shell pair projection only, set $s = (P - k)^2$ and $q^2 = \lambda(s, M^2, m^2)/(4s)$ with $\lambda(x,y,z) = (x - y - z)^2 - 4yz$. At angle cosine $x$ between the initial and final nucleon in the pair rest frame,
\[
 u - M^2 = M^2 + 2m^2 - s + 2q^2(1 - x).
\]
The endpoint values at $x = \pm 1$ are $M^2 + 2m^2 - s$ and $(M^2 - m^2)^2/s - M^2$, giving the scalar angular average
\[
 \frac{1}{4q^2}\log\frac{(M^2 - m^2)^2/s - M^2}{M^2 + 2m^2 - s}
\]
with branch fixed by continuation from the physical region. Hence for $M > m$ the $u$-channel $N\pi$ left-hand cut has upper branch point at precisely $s = M^2 + 2m^2$. At no stage of (1)–(3) is this logarithm sampled on the box momentum grid. Projecting onto complex on-shell pair momenta *before* discretization while treating the crossed exchange as a smooth volume-independent kernel would instead place a nonanalytic function under the finite-volume spectator sum.

As an explicit numerical illustration in the total rest frame ($\mathbf P = \mathbf 0$), take $M = 4$, $m = 1$, $E = 6.5$, and $2\pi/L = \sqrt 3$. A unit-mode spectator has $\omega_k = 2$ and
\[
 s = (6.5 - 2)^2 - 3 = 17.25 \in \left(\frac{225}{16},\, 18\right) = (14.0625,\, 18),
\]
strictly inside the $N\pi$ left-hand cut, while both real four-body denominators in (3) remain strictly negative and regular (the physical four-body threshold is $M + 3m = 7 > 6.5$). The prescription does not claim that every isolated subthreshold four-body loop by itself carries a power-law volume error; rather, it retains the complete finite-volume exchange dependence inside three-body rescattering sums where power-law effects arise. For instance, in the three-body Born string $U_{33}^u G_{0,3} U_{33}^u$ (with $U^u$ from (3) and $\mathcal U^u = L^3 U^u$), the fixed-spectator sum-minus-integral is
\[
 \left[\frac{1}{L^3}\sum_{\mathbf l} - \int\frac{d^3l}{(2\pi)^3}\right]
 \frac{\mathcal U^u(\mathbf p', \mathbf l)\,\mathcal U^u(\mathbf l, \mathbf p)}{z - \omega_k - \omega_l - e_{\mathbf P - \mathbf k - \mathbf l}},
\]
and spectator-changing terms sum the changed momentum similarly. Equations (1)–(2) preserve all such discrete sums before taking any continuum boundary value.

## Minimal finite-parameter ansatz and workflow for the $N\pi\pi$ test

To make clear how the formal framework specializes to the concrete $N\pi\pi$ test problem, we now write down a minimal low-order finite-parameter ansatz for the blocks of $U_L(E)$ and trace how its couplings and counterterms would in principle be constrained from finite-volume energy levels and inserted into $T = U + U G_0 T$. **We emphasize explicitly that executing this pipeline numerically for physical $N\pi\pi$ lattice spectra and solving the coupled spin-$1/2$ continuum integral equation has not been done here and remains open.**

### 1. Benchmark sector, retained blocks, and UV regulator

Take the maximal-isospin $N\pi\pi$ channel $I = 5/2$ (for example $p\pi^+\pi^+$, $I_3 = +5/2$, as studied in Hansen, Romero-López, and Sharpe) in the elastic three-hadron energy window
\[
 M + 2m \le E_{\mathrm{cm}} < M + 3m - \delta \qquad (\delta > 0).
\]
By isospin conservation, neither the one-body nucleon ($I = 1/2$) nor two-body $N\pi$ ($I = 1/2, 3/2$) channels couple to $I = 5/2$; for $I = 3/2$ or $I = 1/2$, those lower-multiplicity blocks are adjoined to $A$, adding corresponding $2\to 2$, $2\to 3$, $2\to 4$ (and for $I = 1/2$, $1\to n$) short-range kernels. For $I = 5/2$, the retained space $C = A \oplus B$ is:

* Three-body block $A = \mathcal H_{N\pi\pi}$ ($p\pi^+\pi^+$, Bose-symmetrized over the two $\pi^+$).
* Four-body block $B = \mathcal H_{N\pi\pi\pi} \oplus \mathcal H_{NN\bar N\pi}$ ($n\pi^+\pi^+\pi^+$ and $pp\bar n\pi^+$ for $I_3 = +5/2$). Retaining both sectors in $B$ implements both time orderings of (3) explicitly and restores the covariant Dirac nucleon propagator on shell. (Alternatively, because $E_{\mathrm{th}}(NN\bar N\pi) - E_{\mathrm{cm}} > 2(M - m)$ stays large throughout $E_{\mathrm{cm}} < M + 3m$, one may move the heavily gapped $NN\bar N\pi$ sector into $Q$ and absorb its Z-graph into the smooth short-range $U_{33}$ block up to exponentially small finite-volume errors; below we keep both explicit in $B$.)
* First omitted threshold in $Q = 1 - C$: the five-body state $N\pi\pi\pi\pi$ at $M + 4m$, separated from the elastic window by at least $m + \delta$.

Fix a single smooth UV vertex regulator $f_\Lambda(q)$ — for example Gaussian $f_\Lambda(q) = \exp(-q^2/\Lambda^2)$ or multipole $f_\Lambda(q) = (1 + q^2/\Lambda^2)^{-\nu}$ with $\nu \ge 2$ and $\Lambda \sim 0.5\text{--}1.5\text{ GeV}$ — identically in finite and infinite volume.

### 2. Minimal low-order finite parametrization of $U_{33,L}$, $U_{34,L}$, and $U_{44,L}$

At leading low-energy effective order (leading $\mathcal O(p^1)$ chiral $\pi NN$ vertex, pair interactions truncated to $S$- and $P$-waves up to $\mathcal O(p^2)$, leading $\mathcal O(p^0\text{--}p^2)$ three-body contact terms, and free dressed-mass four-body propagation), the blocks of $U_L(E)$ take the following explicit finite-parameter form:

1. **One-body mass counterterms $\delta D(\Lambda)$ (diagonal disconnected entries in $U_{33,L}$ only):**
   Because the explicit $3 \leftrightarrow 4$ coupling dresses the nucleon ($N \to N\pi \to N$) and pion ($\pi \to N\bar N \to \pi$) self-energies inside $C$, include diagonal mass-shift counterterms $\delta M^2(\Lambda)/(2e_{\mathbf p})$ for each nucleon/antinucleon and $\delta m^2(\Lambda)/(2\omega_{\mathbf p})$ for each pion in $U_{33,L}$ only, with the following sum restricted to three-particle states:
   \[
    \delta D_\alpha(\Lambda) = \sum_{j \in \alpha,\, N/\bar N} \frac{\delta M^2(\Lambda)}{2e_{\mathbf p_j}} + \sum_{j \in \alpha,\, \pi} \frac{\delta m^2(\Lambda)}{2\omega_{\mathbf p_j}}.
   \]
   These **2 counterterms** are fixed in the isolated one-body $N$ and $\pi$ sectors at the same cutoff $\Lambda$ so that the interacting one-body poles match the physical lattice masses $M$ and $m$; the finite wave-function normalization residues $Z_N(\Lambda)$ and $Z_\pi(\Lambda)$ are extracted from the one-body resolvents at those poles.

2. **$3\to 4$ and $4\to 3$ blocks ($U_{34,L} = U_{43,L}^\dagger$):**
   At leading order ($\mathcal O(p^1)$ in chiral EFT, or $\mathcal O(p^0)$ Yukawa coupling in the scalar model), keep **only** the spectator-disconnected one-body emission/pair-creation vertex (each term carrying two spectator Kronecker deltas $L^3\delta_{\mathbf p',\mathbf p}$, summed over Bose assignments), generated by the regulated pseudovector $\pi NN$ interaction
   \[
    V_{\pi NN}^{(0)} = \frac{g_A^{(0)}(\Lambda)}{2F_\pi}\int d^3x\,\bar\psi_N\gamma^\mu\gamma_5\tau^a\psi_N\,\partial_\mu\pi^a
    \qquad \text{(each vertex multiplied by } f_\Lambda(\mathbf q_{\mathrm{rel}})\text{)}.
   \]
   This introduces **1 bare coupling** $g_{\pi NN}^{(0)}(\Lambda) \equiv M g_A^{(0)}(\Lambda)/F_\pi$ (equivalently in pseudoscalar form up to an $N\pi \to N\pi$ contact redefinition absorbed into $U_{33,L}$). Connected short-range $3\to 4$ vertices (spectator-assisted $N\pi \to N\pi\pi$ or connected $N\pi\pi \to N\pi\pi\pi$ contacts, formally $\mathcal O(p^2\text{--}p^3)$) are omitted at this minimal order: $U_{34,L}^{\mathrm{conn}} = 0$.

3. **$3\to 3$ block ($U_{33,L}$):**
   Decompose into one-body counterterms, disconnected pairwise $(2+1)$ short-range potentials, and a connected short-range three-body contact kernel:
   \[
    U_{33,L} = \delta D_3(\Lambda) + U_{33,L}^{(\pi\pi)+N} + U_{33,L}^{(N\pi)+\pi} + U_{33,L}^{\mathrm{conn}}.
   \]
   * **$\pi^+\pi^+$ ($I=2$) pair term with nucleon spectator ($U_{33,L}^{(\pi\pi)+N}$):** truncated to $S$-wave ($l=0$) up to effective-range order $\mathcal O(p^2)$, with **2 bare parameters** $c_{\pi\pi,0}(\Lambda), c_{\pi\pi,2}(\Lambda)$:
     \[
      v_{\pi\pi}^{(I=2, S)}(q', q) = f_\Lambda(q')f_\Lambda(q)\big[c_{\pi\pi,0}(\Lambda) + c_{\pi\pi,2}(\Lambda)(q'^2 + q^2)\big],
     \]
     where $q, q'$ are pair relative momenta in the pair rest frame (with kinematic normalization $(4\omega_1\omega_2)^{-1/2}$ per pair).
   * **$N\pi^+$ ($I=3/2$) short-range pair term with pion spectator ($U_{33,L}^{(N\pi)+\pi}$):** excludes the $u$-channel nucleon exchange (which is generated explicitly by $U_{34,L}(E - D_4 - U_{44,L})^{-1}U_{43,L}$!) and parametrizes only short-range $I=3/2$ dynamics in the lowest partial waves $S_{31}, P_{31}, P_{33}$ up to $\mathcal O(p^2)$:
     \[
      v_{S_{31}}(q', q) = f_\Lambda(q')f_\Lambda(q)\big[c_{S_{31},0}(\Lambda) + c_{S_{31},2}(\Lambda)(q'^2 + q^2)\big], \qquad
      v_{P_{31}}(q', q) = q' q\, f_\Lambda(q')f_\Lambda(q)\,c_{P_{31},0}(\Lambda),
     \]
     \[
      v_{P_{33}}(q', q; W) = q' q\, f_\Lambda(q')f_\Lambda(q)\left[c_{P_{33},0}(\Lambda) + \frac{g_{\Delta N\pi}^2(\Lambda)}{W - E_\Delta^{(0)}(\mathbf P-\mathbf k)}\right].
     \]
     Here $W=z-\omega_{\mathbf k}$ is the energy left over after removing the spectator pion in the box frame. The pair carries $\mathbf Q=\mathbf P-\mathbf k$. Use $E_\Delta^{(0)}(\mathbf Q)=\sqrt{[M_\Delta^{(0)}(\Lambda)]^2+|\mathbf Q|^2}$. Eliminating a bare moving $\Delta\pi$ state by a Schur complement gives precisely the denominator $z-\omega_{\mathbf k}-E_\Delta^{(0)}(\mathbf Q)$. The previous rest-energy expression is recovered at $\mathbf Q=0$. This introduces **6 bare $I=3/2$ $N\pi$ parameters** ($c_{S_{31},0}, c_{S_{31},2}, c_{P_{31},0}, c_{P_{33},0}, M_\Delta^{(0)}, g_{\Delta N\pi}$), explicitly accommodating the $\Delta(1232)$ resonance in $P_{33}$. (Equivalently, adjoining a bare $\Delta\pi$ two-body channel to $A$ removes explicit $W$-dependence from $v_{P_{33}}$.) Crucially, the bare contact couplings $c_{S_{31},0}(\Lambda), c_{P_{31},0}(\Lambda), c_{P_{33},0}(\Lambda)$ and bare mass $M_\Delta^{(0)}(\Lambda)$ act simultaneously as the finite-cutoff UV counterterms absorbing regulator dependence from the $N\pi$ nucleon-exchange box and self-energy loops.
   * **Connected short-range $3\to 3$ term ($U_{33,L}^{\mathrm{conn}}$):** leading isotropic $\mathcal O(p^0)$ and linear-energy $\mathcal O(p^2)$ contact terms in the lowest total-$J^P$ partial wave (e.g., $J^P = 1/2^+$, with analogous leading contacts if fitting higher irreps such as $J^P = 3/2^+, 1/2^-$):
     \[
      U_{33,L}^{\mathrm{conn}}(E) = \Big[c_{3,0}(\Lambda) + c_{3,E}(\Lambda)(E - E_{\mathrm{th},3})\Big]\prod_{j=1}^3 f_\Lambda(\tilde{\mathbf p}_j')f_\Lambda(\tilde{\mathbf p}_j)
     \]
     (plus a leading $S$-wave $\Delta\pi \to \Delta\pi$ contact $c_{\Delta\pi,0}(\Lambda)$ if a bare $\Delta\pi$ channel is carried explicitly in $A$). Here $c_{3,0}(\Lambda)$ (and $c_{3,E}(\Lambda)$) also serves as the three-body UV counterterm absorbing cutoff dependence from iterated pairwise and crossed-nucleon-exchange three-body loops.

4. **$4\to 4$ block ($U_{44,L}$):**
   * **Minimal leading truncation (0 new four-body couplings):** set $\delta D_4=0$ and $U_{44,L}=0$. The four-body energies in $D_4$ already contain the physical masses. With no five-body sector the isolated self-energy insertions on the external four-body lines have no matching loop in this block. A diagonal shift here would displace a free pole from $d_\alpha$ to $d_\alpha+\delta D_\alpha$. It is therefore omitted. The Schur term now uses $(z-D_4)^{-1}$ exactly at this truncation. Its real denominators are negative below the lightest four-body threshold at fixed total momentum. The tree crossed exchange has the physical masses in Eq. (3). This statement about the kernel does not determine the pole locations after solving the full interacting system. Any future inclusion of one-body shifts in this block would require the corresponding self-energies and a new on-shell matching.
   * **Next-order consistent dressing (optional extension):** include the spectator-disconnected $(2+1+1)$ pairwise interactions $U_{44,L}^{(2+1+1)}$ constructed from the same regulated $\pi\pi$ and $N\pi$ potentials (noting that $n\pi^+$ inside $n\pi^+\pi^+\pi^+$ also accesses $I = 1/2$ $N\pi$ pairs, which then require $I = 1/2$ two-body parameters fixed from $I = 1/2$ $N\pi$ levels), while keeping genuinely connected $(3+1)$ and $4\to 4$ contact terms at zero ($U_{44,L}^{\mathrm{conn}} = 0$) below $M + 3m$.

| Block of $U_L$ | Retained terms at minimal order | Bare couplings / counterterms (fixed $\Lambda$) | Order | Sector fixing parameters |
|---|---|---|---|---|
| 1-body $\delta D$ (in $U_{33}$ only) | Nucleon and pion mass shifts | $\delta M^2(\Lambda),\ \delta m^2(\Lambda)$ | Counterterms | 1-body $N$, $\pi$ lattice masses |
| $U_{34,L},\ U_{43,L}$ | Disconnected $\pi NN$ emission & pair creation ($U_{34}^{\mathrm{conn}}=0$) | $g_{\pi NN}^{(0)}(\Lambda)$ | $\mathcal O(p^1)$ chiral ($\mathcal O(p^0)$ scalar) | Physical $g_A/F_\pi$ or $N\pi$ levels |
| $U_{33,L}^{(\pi\pi)+N}$ | $I=2$ $S$-wave $\pi\pi$ separable contact | $c_{\pi\pi,0}(\Lambda),\ c_{\pi\pi,2}(\Lambda)$ | $\mathcal O(p^0\text{--}p^2)$ | 2-body $I=2$ $\pi\pi$ levels |
| $U_{33,L}^{(N\pi)+\pi}$ | Short-range $I=3/2$ $N\pi$ ($S_{31}, P_{31}, P_{33}$ + bare $\Delta$) | $c_{S_{31},0/2},\ c_{P_{31},0},\ c_{P_{33},0},\ M_\Delta^{(0)},\ g_{\Delta N\pi}$ (also 2-body UV counterterms) | $\mathcal O(p^0\text{--}p^2)$ | 2-body $I=3/2$ $N\pi$ levels (with same $\pi NN$ exchange) |
| $U_{33,L}^{\mathrm{conn}}$ | Connected isotropic $N\pi\pi \to N\pi\pi$ contact | $c_{3,0}(\Lambda),\ c_{3,E}(\Lambda)$ (also 3-body UV counterterms) | $\mathcal O(p^0\text{--}p^2)$ | 3-body $I=5/2$ $N\pi\pi$ levels |
| $U_{44,L}$ | Minimal $U_{44,L}=0$. At next order one may add $2+1+1$ pairs, $U_{44}^{\mathrm{conn}}=0$ | 0 new parameters at minimal order | Leading / subthreshold | Inherited from 1-body (and 2-body at next order) |

### 3. Formal four-stage workflow from finite-volume levels to infinite-volume amplitudes

1. **Stage 1 (1-body calibration):** At chosen $\Lambda$ and bare $g_{\pi NN}^{(0)}(\Lambda)$, solve the regulated one-body $N \oplus N\pi$ and $\pi \oplus N\bar N$ eigenvalue problems to fix $\delta M^2(\Lambda)$ and $\delta m^2(\Lambda)$ to the physical lattice masses $M, m$, and extract the one-body pole residues $Z_N(\Lambda), Z_\pi(\Lambda)$.
2. **Stage 2 (2-body fits):** Fit $\{c_{\pi\pi,0}(\Lambda), c_{\pi\pi,2}(\Lambda)\}$ to finite-volume $I = 2$ $\pi\pi$ energy levels using the identical regulated two-body Hamiltonian quantization condition. Independently fit $\{c_{S_{31},0/2}, c_{P_{31},0}, c_{P_{33},0}, M_\Delta^{(0)}, g_{\Delta N\pi}\}$ (and $g_{\pi NN}^{(0)}(\Lambda)$ if left free) to finite-volume $I = 3/2$ $N\pi$ energy levels via the coupled $\{N\pi\}\oplus\{N\pi\pi, NN\bar N\}$ determinant condition containing the exact same regulated $\pi NN$ crossed-exchange vertex.
3. **Stage 3 (3-body finite-volume fit):** Insert the fixed 1-body and 2-body parameters into the finite-volume $C = A \oplus B$ matrix projected onto the target cubic-box irreps $\Gamma$ at momentum cutoff $p_{\max} \gg \Lambda$ (checked for convergence in $p_{\max}$). Constrain the remaining connected three-body parameters $\{c_{3,0}(\Lambda), c_{3,E}(\Lambda), \dots\}$ by minimizing the $\chi^2$ between the lattice $I=5/2$ $N\pi\pi$ energy spectrum (across multiple volumes $L$, total momenta $\mathbf P$, and irreps $\Gamma$) and the roots $E_n(L)$ of $\det_C[1 - U_L(E)\,G_{0,L}(E)] = 0$ (equivalently Eq. (1), or the Schur-complement condition Eq. (2) away from four-body poles). Repeat at two or more regulator scales $\Lambda$ to verify that cutoff dependence is absorbed by the counterterms within truncation uncertainty.
4. **Stage 4 (Infinite-volume integral equation $T = U + U G_0 T$ and physical amplitude):** Take the exact same fitted kernel $U(z)$ (identical regulator $f_\Lambda$, couplings, and counterterms), replace discrete box sums $\frac{1}{L^3}\sum_{\mathbf p}$ by continuum integrals $\int\frac{d^3p}{(2\pi)^3}$, and solve the coupled Lippmann–Schwinger integral equation
   \[
    T(z) = U(z) + U(z)\,G_0(z)\,T(z), \qquad z = E + i\epsilon,
   \]
   in the retained continuum space $C = A \oplus B$ (or in $A$ using the continuum Schur complement $U_A^{\mathrm{eff}}(z)$). Because $U_{33}$ and $U_{34}$ contain disconnected spectator Kronecker deltas, a numerical continuum solution requires standard Faddeev/AGS rearrangement (isolating disconnected two-body $t$-matrices so that the iterated three-body kernel is compact) together with contour deformation or $+i\epsilon$ extrapolation to navigate the moving two-body+spectator and three-body cuts. Extracting the connected on-shell matrix element $T_{3\to 3}^{\mathrm{conn}}(E + i0)$ at $E = e_{\mathbf p_N} + \omega_{\mathbf p_1} + \omega_{\mathbf p_2} = e_{\mathbf p'_N} + \omega_{\mathbf p'_1} + \omega_{\mathbf p'_2}$ and multiplying by the one-body residue factors $Z_N(\Lambda) Z_\pi(\Lambda)^2$ and relativistic normalization $\prod\sqrt{2\omega_i}$ (equivalently applying the Haag–Ruelle spectral reduction below) yields the physical connected amplitude $\mathcal M_{3\to 3}$.

Again, Stages 1–4 specify the concrete formal procedure for the $N\pi\pi$ test; performing the full 3D spin-$1/2$ finite-volume lattice fit and solving the coupled continuum Faddeev/AGS equations numerically remain open work.

## Map to scattering

Restore continuum momentum delta functions and integration measures in the same cut equations. For canonical normalization $\langle \mathbf p'|\mathbf p\rangle = (2\pi)^3\delta^3(\mathbf p' - \mathbf p)$, use $d^3p/(2\pi)^3$ per independent momentum, with symmetrization or identical-particle factorials once. Using the common infinite-volume kernel $U(z)$, solve
\[
 G_0 = (z - D)^{-1}, \qquad T = U + U G_0 T, \qquad G = G_0 + G_0 T G_0.
\]
Products here are integral equations in the full retained spaces; one may equivalently eliminate $B$ via the continuum inverse. Evaluate at $\operatorname{Im} z > 0$ first and take boundary values **after** integration. By (1), $G$ is the compression of the full interacting resolvent onto $C$. Connected amputated matrix elements on shell with physical one-body pole normalizations give the scattering amplitude, including $2 \leftrightarrow 3$ when lower channels are present. Do not multiply a bare transition matrix containing spectator self-energies by a guessed external factor.

For precision, the following wave-packet reduction expresses the $S$-matrix entirely in terms of $G$ and one-body normalizations, including when $U(z)$ is energy dependent, and explains why projecting onto $C$ alone suffices. Assume the standard massive scattering hypotheses: isolated stable one-particle mass shells, almost-local interpolators with nonzero pole overlap, and well-defined massive scattering limits. For $N, \pi$, take the lightest states of their quantum numbers, with spectral gaps above them on the compact momentum sets used. In vacuum-adapted variables, let $b_j^\dagger$ create a free basis particle of the retained space from the empty vacuum. Smooth spatial smearings of $b_j^\dagger$ are almost local by the massive free dispersion multipliers and rapid spatial decay of the vacuum dressing. Normalize each operator by its one-particle matrix element obtained from the one-body pole residue in that sector (inverting the overlap matrix on a multiplet). Set
\[
 F(t) = \prod_j b_j^\dagger(f_j e^{-i\omega_j t})\,|0\rangle
\]
with this normalization understood, using compact, sufficiently small momentum supports and pairwise disjoint velocity supports within each packet product. Crucially, $F(t)$ lies entirely in $C$. Work fiberwise in total momentum or smear over $\mathbf P$ as well.

Choose a smooth compact energy filter $\chi$ equal to one on the sums of the external mass-shell energies and supported strictly below any sum obtained by replacing even one particle mass with the next spectral threshold at those momenta (possible by narrowing the momentum supports), with one filter per external packet product. Then
\[
 \lim_{t\to\pm\infty} e^{i H t}\chi(H) F(t)
\]
is the corresponding outgoing or incoming scattering state. Indeed, writing $\chi(H)$ as a Fourier average of common time translations, on separated packets one splits each individual creation operator by smooth energy-transfer cutoffs into a mass-shell neighborhood, transfers above the gap, and a remainder annihilating the vacuum. The last commutes past the other operators (with graded sign) onto the vacuum with vanishing error by almost locality and velocity separation. For the high-transfer piece, use a smooth step from zero to one across the gap (its derivative is smooth and compactly supported, so its time kernel decays rapidly away from zero and its singularity at zero is a delta plus principal value controlled by one time derivative available under the UV regulator). The gap and support of $\chi$ eliminate every all-positive combination containing a high transfer, leaving only the isolated-shell factors — the standard Haag–Ruelle approximants with normalized one-particle wavefunctions.

Consequently, the physical wave-packet scattering matrix element is
\[
 \lim_{t\to+\infty,\, s'\to-\infty}
 \int e^{-i E (t - s')} \overline{\chi_f(E)}\chi_i(E)\,
 \langle F_f(t)|\,d\mathsf P_C(E)\,|F_i(s')\rangle,
 \qquad
 d\mathsf P_C(E) = \lim_{\epsilon\downarrow 0}\frac{G(E - i\epsilon) - G(E + i\epsilon)}{2\pi i}\,dE.
\]
This is the spectral theorem between two vectors in $C$ followed by the asymptotic limits, automatically incorporating all energy-derivative normalization factors of a reduced kernel. Subtract the identity and products of lower-cluster scattering elements (in particular two-body amplitudes times spectator deltas computed by the same rule) to isolate the connected part, then undo the packet smearing and overall momentum conservation delta. Alternatively, in perturbation theory, the unique factorization across successive retained cuts reconstructs every time ordering identically, so ordinary LSZ reduction with external one-body pole residues and exclusion of external reducible insertions yields the same scattering map. No subthreshold $N\pi$ pole is used as a surrogate for an open $N\pi$ channel.

## Independent checks and limitations

The accompanying script `verify.py` (with recorded output in `check.txt`) performs the following algebraic and finite-section checks:

1. **Symbolic kinematic and propagator identities:** Verifies both $N\pi$ left-hand-cut endpoints $M^2 + 2m^2 - s$ and $(M^2 - m^2)^2/s - M^2$, the scalar on-shell recombination of both crossed four-body time orderings into $1/((r^0)^2 - e_r^2)$, and the $4\times 4$ Dirac propagator time-ordered decomposition in metric $(+---)$.
2. **Collinear 6+55-state scalar 3D-box section ($M=4, m=1, E=6.5, 2\pi/L = \sqrt 3$):** Explicitly builds the cubic emission and pair-creation transition matrix $W$ in the occupation basis (6 three-body and 55 four-body states) at spectator invariant $s_2 = 17.25 \in (225/16, 18)$ inside the left-hand cut. Checks that the transition $k=1, p=0, p'=-1$ reproduces Eq. (3) (`-0.0005260333729`) including both time orderings, and verifies the Schur-complement determinant identity, below-threshold eigenvalues, complex compressed resolvent, and transition equation $G = G_0 + G_0 T G_0$.
3. **Toy finite-parameter coupling-recovery check with nonzero $U_{33}, U_{34}, U_{44}$:** This separate algebraic stress test deliberately uses a nonphysical offset, outside the minimal ansatz. On the same 6+55-state collinear scalar section, it adds a regulated short-range $3\to 3$ background plus contact kernel $U_{33} = U_{33}^{\mathrm{bg}} + c_3 u u^T$ (true $c_3 = 0.15$) and a diagonal $4\to 4$ mass shift $U_{44} = \delta_4 I_{55}$. Verifies $\det(E - D - U_L) = \det(E - D)\det(1 - U_L G_{0,L}(E))$, recovers $c_3 = 0.150000000000$ from a below-threshold finite-volume level $E_*$ via $\det(1 - U_L G_{0,L}(E_*)) = 0$ and the Schur complement, and verifies the full coupled transition equation $T = U + U G_0 T$ and compressed resolvent identity at complex energy $z = E + 0.03i$.

**Limitations:** These checks validate the algebraic block mechanism and toy inverse-to-transition workflow on a small collinear scalar section. They do **not** constitute a phenomenological $N\pi\pi$ lattice fit, a 3D spin-$1/2$ cubic-irrep implementation, a numerical solution of the coupled continuum Faddeev/AGS integral equation, or a formula using only on-shell two-body partial waves and a scheme-independent three-body $K$-matrix. Avoiding the singular on-shell pair projection comes at the price of a larger real-momentum system and off-shell regulator-scheme dependence of intermediate kernels; completing the numerical $N\pi\pi$ implementation and continuum extraction remains open.
