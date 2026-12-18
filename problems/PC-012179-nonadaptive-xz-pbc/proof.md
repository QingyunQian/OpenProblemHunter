# Structural Characterization and Dual Complexity-Theoretic Barrier for PC-012179 (Nonadaptive $X$- and $Z$-Type Pauli-Based Computation)

## Executive Summary & Honest Verdict

**Problem (`PC-012179`).** Prepare $m = \mathrm{poly}(n)$ qubits in copies of $|H\rangle = \cos(\pi/8)|0\rangle + \sin(\pi/8)|1\rangle$. Apply a list, fixed before any outcomes are observed, of $L = \mathrm{poly}(n)$ ideal nondestructive Pauli measurements $P_1, \dots, P_L \in \{I, X\}^{\otimes m} \cup \{I, Z\}^{\otimes m}$. A uniform polynomial-time classical computation chooses $(P_1, \dots, P_L)$ from the input $x \in \{0, 1\}^n$ and computes a decision bit from the observed outcomes $(s_1, \dots, s_L) \in \{\pm 1\}^L$ using the ordinary outcome distribution without postselection. *Is this model sufficient to implement every bounded-error quantum polynomial-time decision computation ($\mathsf{BQP}$)?*

Let $\mathsf{NA\text{-}XZ\text{-}PBC}$ denote the class of decision problems decidable with bounded error by this model, and let $\mathsf{NA\text{-}CSS\text{-}PBC}$ denote the subclass in which the operators $P_1, \dots, P_L$ are additionally required to pairwise commute.

**Verdict: Partial result — unconditionally barrier-locked on both sides (`PC-012179` remains open; conditional NO follows from $\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ only under an unproven quantum-depth hypothesis).**
We resolve the exact internal structure of the model and prove that **an unconditional resolution of `PC-012179` in either direction would settle a major open problem in complexity theory**:

1. **Theorem 1 (Exact Collapse of Non-Commuting Sequences to Commuting CSS Measurements).** Even though `PC-012179` allows arbitrary *non-commuting* fixed lists $P_1, \dots, P_L \in \{I, X\}^{\otimes m} \cup \{I, Z\}^{\otimes m}$, every such computation is *exactly* weakly equivalent (via deterministic classical $\mathrm{poly}(m, L)$ compilation) to measuring a **single fixed, pairwise-commuting, independent CSS stabilizer group** $\mathcal{G} = \langle A_1, \dots, A_{k_X}, B_1, \dots, B_{k_Z} \rangle$ ($A_i \in \{I, X\}^{\otimes m}$, $B_j \in \{I, Z\}^{\otimes m}$, $A_i B_j = B_j A_i$, $k_X + k_Z \le m$) on $|H\rangle^{\otimes m}$, combined with $r \le L$ independent uniform random coins and a fixed $\mathbb{F}_2$-affine output map. In particular,
   $$\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{NA\text{-}CSS\text{-}PBC}.$$
2. **Theorem 2 (Purely-CNOT Diagonalization & Strictly Depth-5 Compilation).** Every commuting CSS stabilizer group $\mathcal{G}$ on $m$ qubits is diagonalized by a purely-CNOT unitary $U_M$ ($M \in \mathrm{GL}_m(\mathbb{F}_2)$) into single-qubit $X_1, \dots, X_{k_X}$ and $Z_{k_X+1}, \dots, Z_{k_X+k_Z}$ measurements. Via parallel Bell-pair gate teleportation, every $\mathrm{NA\text{-}XZ\text{-}PBC}$ instance is exactly weakly simulated by a **single depth-5 quantum circuit** (using only 1- and 2-qubit gates, no unbounded fanout) followed by classical polynomial-time postprocessing. Combined with an explicit $\mathsf{BPP}$ inclusion gadget ($Z_1, X_1, \dots, Z_r, X_r$), this establishes the unconditional sandwich
   $$\mathsf{BPP} \;\subseteq\; \mathsf{NA\text{-}XZ\text{-}PBC} \;=\; \mathsf{NA\text{-}CSS\text{-}PBC} \;\subseteq\; \mathsf{CM} \;\subseteq\; \mathsf{P}^{\mathsf{QNC}_5[1]} \;\subseteq\; \mathsf{BQNC}_5^{\mathsf{BPP}} \cap \mathsf{BPP}^{\mathsf{BQNC}_5} \;\subseteq\; \mathsf{BQP}.$$
3. **Theorem 3 (Dual Complexity-Theoretic Obstruction).**
   - *(Barrier to proving NO unconditionally):* Because $\mathsf{BPP} \subseteq \mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{BQP}$ unconditionally, any unconditional proof that $\mathsf{NA\text{-}XZ\text{-}PBC} \neq \mathsf{BQP}$ immediately proves **$\mathsf{BPP} \neq \mathsf{BQP}$** (and hence $\mathsf{P} \neq \mathsf{PSPACE}$).
   - *(Barrier to proving YES / Conditional NO):* Conversely, any proof that $\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{BQP}$ immediately collapses $\mathsf{BQP} = \mathsf{CM} = \mathsf{P}^{\mathsf{QNC}_5[1]} = \mathsf{BQNC}_5^{\mathsf{BPP}} = \mathsf{BPP}^{\mathsf{BQNC}_5} = \mathsf{BPP}^{\mathsf{BQNC}}$, compressing all polynomial-depth quantum decision computations to a single depth-5 quantum circuit plus classical postprocessing—strictly stronger than Jozsa's open conjecture ($\mathsf{BQP} = \mathsf{BQNC}^{\mathsf{BPP}}$). Only an oracle separation is known (`arXiv:1909.10303`, Corollaries 7.6 and 8.12): there exists a decision oracle $\mathcal{O}$ with $\mathsf{BQP}^{\mathcal{O}} \not\subseteq (\mathsf{BQNC}^{\mathsf{BPP}})^{\mathcal{O}} \cup (\mathsf{BPP}^{\mathsf{BQNC}})^{\mathcal{O}}$, so no relativizing or black-box circuit-compilation construction can yield a positive answer, while $\mathsf{BQP} \not\subseteq \mathsf{BPP}^{\mathsf{BQNC}}$ itself is the negation of Jozsa's open depth-collapse conjecture. Thus `PC-012179` remains open unconditionally; combining the proved containment $\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ with the unproven hypothesis $\mathsf{BQP} \not\subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ (or the stronger unproven negation $\mathsf{BQP} \not\subseteq \mathsf{BPP}^{\mathsf{BQNC}}$) gives a **conditional NO**.
4. **Theorem 4 (Coding-Theoretic Characterization, Rebit-Wigner POVM Separation from CM, and Postselected Universality $\mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{PP}$).** Despite collapsing to commuting CSS measurements whose POVM elements all have non-negative rebit Wigner functions (Delfosse et al., `arXiv:1409.5170`, Theorem 1)—strictly excluding non-CSS Clifford-Magic POVMs such as the triangle graph state $|K_3\rangle$—we prove from first principles (via a 4-column linear-code AND-gate gadget and geometric scale sweep at $\theta = \tan(\pi/8) = \sqrt{2} - 1$) that **with postselection**,
   $$\mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{PostBQP} = \mathsf{PP}.$$
   Consequently (via Bremner, Jozsa, and Shepherd, `arXiv:1005.1407`, Theorem 2 and Corollary 1), strong classical simulation of $\mathrm{NA\text{-}XZ\text{-}PBC}$ is $\#\mathsf{P}$-hard, and weak classical sampling of $\mathrm{NA\text{-}XZ\text{-}PBC}$ up to any constant multiplicative error $c \ge 1$ (in particular $1 \le c < \sqrt{2}$) collapses the Polynomial Hierarchy to its third level ($\mathsf{PH} = \Delta_3^p$).

All algebraic identities, reductions, depth-5 teleportation circuits, Wigner function bounds, and postselected CSS constructions are independently verified to machine precision ($\le 10^{-14}$) in `verify_all.py` (see `verification_output.txt`).

---

## 1. Formal Model and Notation

For an integer $m \ge 1$, let $\mathcal{P}_m$ denote the $m$-qubit Pauli group modulo phases $\{ \pm 1, \pm i \}$, and identify Hermitian Pauli operators with signed tensor products of $\{I, X, Y, Z\}$. For $r, s \in \mathbb{F}_2^m$, write
$$X(r) := \bigotimes_{q=1}^m X_q^{r_q} \in \{I, X\}^{\otimes m}, \qquad Z(s) := \bigotimes_{q=1}^m Z_q^{s_q} \in \{I, Z\}^{\otimes m}.$$
Let $\mathcal{P}_{\mathrm{XZ}}(m) := \{X(r) : r \in \mathbb{F}_2^m\} \cup \{Z(s) : s \in \mathbb{F}_2^m\}$. Note that $X(r) Z(s) = (-1)^{r \cdot s} Z(s) X(r)$, where $r \cdot s = \sum_{q=1}^m r_q s_q \pmod 2$.

Let $|H\rangle := \cos(\pi/8)|0\rangle + \sin(\pi/8)|1\rangle$, which is the $+1$ eigenstate of the Hadamard gate $H = (X + Z)/\sqrt{2}$. Set
$$\alpha := \cos(\pi/8), \qquad \beta := \sin(\pi/8), \qquad \theta := \frac{\beta}{\alpha} = \tan(\pi/8) = \sqrt{2} - 1, \qquad p := \sin^2(\pi/8) = \frac{2 - \sqrt{2}}{4}.$$

**Definition 1 ($\mathrm{NA\text{-}XZ\text{-}PBC}$ and $\mathsf{NA\text{-}XZ\text{-}PBC}$).**
A *nonadaptive $X$- and $Z$-type Pauli-based computation* ($\mathrm{NA\text{-}XZ\text{-}PBC}$) on $m$ qubits is specified by a fixed ordered list $\mathbf{P} = (P_1, \dots, P_L)$ with $P_t \in \mathcal{P}_{\mathrm{XZ}}(m)$. Starting from $|\psi_0\rangle = |H\rangle^{\otimes m}$, the operators $P_1, \dots, P_L$ are measured sequentially and nondestructively: at step $t$, outcome $s_t \in \{+1, -1\}$ occurs with probability $\|\Pi_{P_t}(s_t) |\psi_{t-1}\rangle\|^2$, where $\Pi_P(s) := \frac{1}{2}(I + s P)$, projecting the state onto $|\psi_t\rangle \propto \Pi_{P_t}(s_t) |\psi_{t-1}\rangle$. Thus the joint outcome distribution over $\vec{s} = (s_1, \dots, s_L) \in \{\pm 1\}^L$ is
$$\Pr_{\mathbf{P}}(\vec{s}) = \bigl\| K(\vec{s}) |H\rangle^{\otimes m} \bigr\|^2, \qquad K(\vec{s}) := \Pi_{P_L}(s_L) \cdots \Pi_{P_1}(s_1).$$
A decision problem (language $L_{\mathrm{dec}} \subseteq \{0, 1\}^*$, or promise problem) belongs to $\mathsf{NA\text{-}XZ\text{-}PBC}$ if there exist uniform polynomial-time classical algorithms that, given $x \in \{0, 1\}^n$:
1. output $m, L = \mathrm{poly}(n)$ and a fixed list $\mathbf{P}_x = (P_1, \dots, P_L) \in \mathcal{P}_{\mathrm{XZ}}(m)^L$; and
2. given $x$ and a sample $\vec{s} \sim \Pr_{\mathbf{P}_x}$, output a decision bit $f(x, \vec{s}) \in \{0, 1\}$ satisfying $\Pr[f(x, \vec{s}) = 1] \ge 2/3$ if $x \in L_{\mathrm{dec}}$ and $\Pr[f(x, \vec{s}) = 1] \le 1/3$ if $x \notin L_{\mathrm{dec}}$.

If $\mathbf{P}_x$ is additionally restricted to pairwise commuting operators (forming a CSS stabilizer group), we denote the resulting model and decision class by $\mathrm{NA\text{-}CSS\text{-}PBC}$ and $\mathsf{NA\text{-}CSS\text{-}PBC}$.

---

## 2. Theorem 1: Exact Collapse of Non-Commuting $X/Z$-PBC to Commuting CSS-PBC

A priori, allowing non-commuting operators in the fixed sequence $(P_1, \dots, P_L)$ might appear strictly stronger than commuting CSS measurements, because anticommuting $X$- and $Z$-type measurements induce code deformations and non-CSS intermediate Clifford unitaries (analogous to measurement-only Clifford dynamics). We prove that without adaptivity, all non-commuting measurements collapse completely into a single fixed commuting CSS stabilizer measurement plus fair coin flips and $\mathbb{F}_2$-affine postprocessing.

### Lemma 1.1 (Pauli-Factorized Anticommuting Pullback)
Let $A, B \in \mathcal{P}_m$ be Hermitian Pauli operators satisfying $A^2 = B^2 = I$ and $AB = -BA$. Let $|\phi\rangle$ be any $m$-qubit state satisfying $A |\phi\rangle = \mu |\phi\rangle$ with $\mu \in \{+1, -1\}$. Then:
1. Measuring $B$ on $|\phi\rangle$ yields $s \in \{+1, -1\}$ with probability **exactly $1/2$** each.
2. Defining the **outcome-independent** Clifford unitary
   $$W_+ := \frac{A + B}{\sqrt{2}} = W_+^\dagger$$
   and the Hermitian Pauli operator $Q_{AB} := i A B$ ($Q_{AB}^\dagger = Q_{AB}$, $Q_{AB}^2 = I$), the normalized post-measurement state for outcome $s \in \{+1, -1\}$ satisfies
   $$\frac{I + s B}{\sqrt{2}} |\phi\rangle = \mu (-i)^{(1 - \mu s)/2} \, Q_{AB}^{(1 - \mu s)/2} \, W_+ |\phi\rangle.$$
   In particular, up to global phase, the post-measurement state differs from $W_+ |\phi\rangle$ solely by the **Pauli operator** $Q_{AB}^{(1 - \mu s)/2}$.

*Proof.*
Since $A |\phi\rangle = \mu |\phi\rangle$, we have
$$\frac{I + s B}{\sqrt{2}} |\phi\rangle = \frac{\mu A + s B}{\sqrt{2}} |\phi\rangle = \mu \frac{A + (\mu s) B}{\sqrt{2}} |\phi\rangle.$$
Because $A^2 = B^2 = I$ and $AB = -BA$, the operator $W_\epsilon := (A + \epsilon B)/\sqrt{2}$ is unitary and Hermitian for $\epsilon \in \{+1, -1\}$: $W_\epsilon^\dagger W_\epsilon = \frac{1}{2}(A^2 + B^2 + \epsilon(AB + BA)) = I$. Hence $\|(I + s B)|\phi\rangle / 2\|^2 = \frac{1}{2} \|W_{\mu s} |\phi\rangle\|^2 = \frac{1}{2}$, proving (1) (cf. Bravyi, Smith, and Smolin, `arXiv:1506.01396`, Sec. V; Yoganathan, Jozsa, and Strelchuk, `arXiv:1806.03200`, Lemma 3.3).

For (2), compute $(AB) W_+$ directly using $AB = -BA$ and $A^2 = B^2 = I$:
$$(A B) W_+ = \frac{A B A + A B^2}{\sqrt{2}} = \frac{-A^2 B + A}{\sqrt{2}} = \frac{A - B}{\sqrt{2}} = W_-.$$
Since $Q_{AB} = i A B$, we have $A B = -i Q_{AB}$, so $W_- = (-i) Q_{AB} W_+$. Combining $\epsilon = +1$ and $\epsilon = -1$ gives $W_{\mu s} = (-i)^{(1 - \mu s)/2} Q_{AB}^{(1 - \mu s)/2} W_+$. Finally, $W_+$ is Clifford because for any Pauli $R$, $W_+ R W_+^\dagger$ equals $R$ (if $R$ commutes with both $A, B$), $-R$ (if $R$ anticommutes with both), $R A B$ (if $R$ commutes with $A$ and anticommutes with $B$), or $R B A$ (if $R$ anticommutes with $A$ and commutes with $B$), all of which are Pauli operators. $\square$

### Lemma 1.2 (Nonadaptive Clifford Pullback for Arbitrary Pauli Lists)
Let $\mathbf{P} = (P_1, \dots, P_L)$ be any fixed ordered list of Hermitian $m$-qubit Pauli operators (not necessarily commuting, and not even restricted to $\mathcal{P}_{\mathrm{XZ}}(m)$), measured sequentially on an arbitrary $m$-qubit state $|\psi_0\rangle$. Then there exist, computable from $\mathbf{P}$ in deterministic classical $\mathrm{poly}(m, L)$ time:
- a **fixed**, pairwise-commuting, independent list of Hermitian Pauli operators $M_1, \dots, M_k$ ($k \le m$),
- an integer $r \le L$, and
- fixed $\mathbb{F}_2$-affine functions $\ell_1, \dots, \ell_L : \mathbb{F}_2^k \times \mathbb{F}_2^r \to \mathbb{F}_2$,

such that the joint outcome distribution $\Pr_{\mathbf{P}}(s_1, \dots, s_L)$ on $|\psi_0\rangle$ is **identical** to the distribution obtained by:
1. measuring the commuting observables $M_1, \dots, M_k$ on $|\psi_0\rangle$ to obtain eigenvalues $\mu_j = (-1)^{\hat{\mu}_j}$ ($\hat{\mu} \in \mathbb{F}_2^k$);
2. sampling $r$ independent uniformly random bits $c = (c_1, \dots, c_r) \in \mathbb{F}_2^r$; and
3. setting $s_t = (-1)^{\ell_t(\hat{\mu}, c)}$ for $t = 1, \dots, L$.

Furthermore, for every outcome string $\vec{s} \in \{\pm 1\}^L$ with $\Pr_{\mathbf{P}}(\vec{s}) > 0$, the POVM element $F(\vec{s}) := K(\vec{s})^\dagger K(\vec{s})$ satisfies
$$F(\vec{s}) = \frac{1}{2^r} \prod_{j=1}^k \frac{I + \mu_j(\vec{s}) M_j}{2},$$
where $\mu_j(\vec{s}) \in \{\pm 1\}$ is uniquely determined by $\vec{s}$.

*Proof.*
We maintain by induction on $t = 0, 1, \dots, L$ the following data, all independent of measurement outcomes except where explicitly indicated:
- a fixed list of independent pairwise-commuting Hermitian Paulis $M_1, \dots, M_k$ ($k \le m$) measured on $|\psi_0\rangle$ with outcomes $\mu_j = (-1)^{\hat{\mu}_j}$;
- $r$ independent uniform coin bits $c_1, \dots, c_r \in \mathbb{F}_2$;
- a **fixed** (outcome-independent) Clifford unitary $C_t$;
- a finite list of pairs $\{(Q_\alpha, e_\alpha)\}_{\alpha=1}^{r}$ where each $Q_\alpha$ is a fixed Hermitian Pauli and each $e_\alpha : \mathbb{F}_2^k \times \mathbb{F}_2^r \to \mathbb{F}_2$ is a fixed $\mathbb{F}_2$-affine function, defining the outcome-dependent Pauli operator $E_t(\hat{\mu}, c) := \prod_{\alpha=1}^r Q_\alpha^{e_\alpha(\hat{\mu}, c)}$;
- fixed $\mathbb{F}_2$-affine functions $\ell_1, \dots, \ell_t$ giving $s_u = (-1)^{\ell_u(\hat{\mu}, c)}$ for $u \le t$;

such that for every realization $(\hat{\mu}, c)$, the unnormalized post-measurement state after step $t$ satisfies (up to global phase)
$$K_t(\vec{s}_{\le t}) |\psi_0\rangle = \frac{1}{2^{r/2}} \, E_t(\hat{\mu}, c) \, C_t \, \Bigl(\prod_{j=1}^k \Pi_{M_j}(\mu_j)\Bigr) |\psi_0\rangle.$$

For $t = 0$, take $k = r = 0$, $C_0 = I$, $E_0 = I$. For the inductive step from $t-1$ to $t$, let $|\phi\rangle := (\prod_{j=1}^k \Pi_{M_j}(\mu_j)) |\psi_0\rangle$. Conjugating $P_t$ past $E_{t-1}(\hat{\mu}, c)$ yields
$$E_{t-1}(\hat{\mu}, c)^\dagger P_t E_{t-1}(\hat{\mu}, c) = (-1)^{\gamma_t(\hat{\mu}, c)} P_t, \qquad \gamma_t(\hat{\mu}, c) := \bigoplus_{\alpha : Q_\alpha P_t = -P_t Q_\alpha} e_\alpha(\hat{\mu}, c),$$
which is a fixed $\mathbb{F}_2$-affine function of $(\hat{\mu}, c)$. Setting $\tilde{P}_t := C_{t-1}^\dagger P_t C_{t-1}$ (a fixed Hermitian Pauli computable in $O(m^2)$ time via symplectic tableau updates) and $\tilde{s}_t := (-1)^{\gamma_t(\hat{\mu}, c)} s_t$, we have
$$\Pi_{P_t}(s_t) E_{t-1} C_{t-1} |\phi\rangle = E_{t-1} C_{t-1} \Pi_{\tilde{P}_t}(\tilde{s}_t) |\phi\rangle.$$
There are three mutually exclusive cases, determined purely classically from $\tilde{P}_t$ and $\{M_1, \dots, M_k\}$:

- **Case 1 ($\tilde{P}_t$ anticommutes with some $M_j$).** Pick the smallest index $j_0 \in \{1, \dots, k\}$ with $\tilde{P}_t M_{j_0} = - M_{j_0} \tilde{P}_t$. Since $M_{j_0} |\phi\rangle = \mu_{j_0} |\phi\rangle$, Lemma 1.1 shows that $\tilde{s}_t$ (and hence $s_t$) is uniformly random in $\{+1, -1\}$, independent of $(\hat{\mu}, c)$ and $|\psi_0\rangle$. Introduce a fresh fair coin $c_{r+1} \in \mathbb{F}_2$ and set $\ell_t(\hat{\mu}, c) := c_{r+1}$. Then $(1 - \tilde{s}_t)/2 = \gamma_t(\hat{\mu}, c) \oplus c_{r+1}$, and the exponent $(1 - \mu_{j_0} \tilde{s}_t)/2$ is the $\mathbb{F}_2$-affine form
  $$e_{r+1}(\hat{\mu}, c) := \hat{\mu}_{j_0} \oplus \gamma_t(\hat{\mu}, c) \oplus c_{r+1}.$$
  By Lemma 1.1, up to global phase,
  $$\Pi_{\tilde{P}_t}(\tilde{s}_t) |\phi\rangle = \frac{1}{\sqrt{2}} \, \bigl(i M_{j_0} \tilde{P}_t\bigr)^{e_{r+1}(\hat{\mu}, c)} \, W_+ |\phi\rangle, \qquad W_+ := \frac{M_{j_0} + \tilde{P}_t}{\sqrt{2}}.$$
  Pulling $(i M_{j_0} \tilde{P}_t)^{e_{r+1}}$ left past $C_{t-1}$ gives $Q_{r+1} := C_{t-1} (i M_{j_0} \tilde{P}_t) C_{t-1}^\dagger$ (a fixed Hermitian Pauli!), so updating $E_t := E_{t-1} Q_{r+1}^{e_{r+1}}$ and $C_t := C_{t-1} W_+$ preserves the inductive invariant (notice that $|\phi\rangle$ and $\{M_1, \dots, M_k\}$ are untouched!) while multiplying the scalar prefactor by $2^{-1/2}$.

- **Case 2 ($\tilde{P}_t$ commutes with all $M_1, \dots, M_k$ and is dependent on them).** Then $\tilde{P}_t = (-1)^{\eta_t} \prod_{j \in J_t} M_j$ for a fixed $\eta_t \in \mathbb{F}_2$ and $J_t \subseteq \{1, \dots, k\}$ (found by Gaussian elimination over $\mathbb{F}_2$). On $|\phi\rangle$, $\tilde{P}_t |\phi\rangle = (-1)^{\eta_t \oplus \bigoplus_{j \in J_t} \hat{\mu}_j} |\phi\rangle$, so outcome $\tilde{s}_t$ is deterministic, giving the $\mathbb{F}_2$-affine form $\ell_t(\hat{\mu}, c) := \gamma_t(\hat{\mu}, c) \oplus \eta_t \oplus \bigoplus_{j \in J_t} \hat{\mu}_j$. Set $C_t := C_{t-1}$ and $E_t := E_{t-1}$.

- **Case 3 ($\tilde{P}_t$ commutes with all $M_1, \dots, M_k$ and is independent of them).** Append $M_{k+1} := \tilde{P}_t$ (so $k \leftarrow k + 1 \le m$), set $\ell_t(\hat{\mu}, c) := \gamma_t(\hat{\mu}, c) \oplus \hat{\mu}_{k+1}$, and keep $C_t := C_{t-1}$, $E_t := E_{t-1}$.

After $t = L$, taking squared norms gives $\Pr_{\mathbf{P}}(\vec{s}) = \sum_{(\hat{\mu}, c) : \ell(\hat{\mu}, c) = \hat{s}} 2^{-r} \|\prod_{j=1}^k \Pi_{M_j}(\mu_j) |\psi_0\rangle\|^2$. Moreover, at every Case 1 step the new coin $c_{r+1}$ equals $\hat{s}_t$, and at every Case 3 step $\hat{\mu}_{k+1} = \hat{s}_t \oplus \gamma_t(\hat{\mu}_{\le k}, c)$ is uniquely determined by $\vec{s}_{\le t}$; thus $(\hat{\mu}, c)$ is a bijection onto the support of $\Pr_{\mathbf{P}}$, yielding $K(\vec{s})^\dagger K(\vec{s}) = 2^{-r} \prod_{j=1}^k \Pi_{M_j}(\mu_j(\vec{s}))$. All $L$ steps run in deterministic classical $\mathrm{poly}(m, L)$ time. $\square$

### Lemma 1.3 (Backward CSS Preservation)
If every $P_t \in \mathcal{P}_{\mathrm{XZ}}(m)$ ($t = 1, \dots, L$), then the commuting stabilizer group $\mathcal{G} := \langle M_1, \dots, M_k \rangle$ produced by Lemma 1.2 is a **CSS stabilizer group**: there exist $k_X$ independent $X$-type operators $A_1, \dots, A_{k_X} \in \{I, X\}^{\otimes m}$ and $k_Z$ independent $Z$-type operators $B_1, \dots, B_{k_Z} \in \{I, Z\}^{\otimes m}$ with $k_X + k_Z = k$ and $A_i B_j = B_j A_i$ for all $i, j$, such that (up to signs) $\mathcal{G} = \langle A_1, \dots, A_{k_X}, B_1, \dots, B_{k_Z} \rangle$.

*Proof.*
Pick any outcome string $\vec{s} \in \{\pm 1\}^L$ with $\Pr_{\mathbf{P}}(\vec{s}) > 0$ (which exists since $\sum_{\vec{s}} \Pr_{\mathbf{P}}(\vec{s}) = 1$). By Lemma 1.2,
$$F(\vec{s}) = K(\vec{s})^\dagger K(\vec{s}) = \Pi_{P_1}(s_1) \cdots \Pi_{P_{L-1}}(s_{L-1}) \Pi_{P_L}(s_L) \Pi_{P_{L-1}}(s_{L-1}) \cdots \Pi_{P_1}(s_1) = \frac{1}{2^r} \prod_{j=1}^k \frac{I + \mu_j(\vec{s}) M_j}{2} \neq 0.$$
We show by backward induction for $t = L, L-1, \dots, 1$ that the operator
$$F_t := \Pi_{P_t}(s_t) \cdots \Pi_{P_L}(s_L) \cdots \Pi_{P_t}(s_t)$$
is a nonzero scalar multiple of a **CSS stabilizer projector** $\Pi_{\mathcal{S}_X^{(t)}} \Pi_{\mathcal{S}_Z^{(t)}}$, where $\mathcal{S}_X^{(t)}$ is generated by signed $X$-type operators, $\mathcal{S}_Z^{(t)}$ is generated by signed $Z$-type operators, and every element of $\mathcal{S}_X^{(t)}$ commutes with every element of $\mathcal{S}_Z^{(t)}$.

- *Base case ($t = L+1$):* $F_{L+1} = I$ has trivial CSS stabilizer group $\{I\}$.
- *Inductive step ($t+1 \to t$):* Suppose $F_{t+1} = \lambda \Pi_{\mathcal{S}_X} \Pi_{\mathcal{S}_Z}$ with $\lambda > 0$, and without loss of generality suppose $P_t \in \{I, X\}^{\otimes m}$ (the case $P_t \in \{I, Z\}^{\otimes m}$ is identical with $X \leftrightarrow Z$). Since $P_t$ is $X$-type, $P_t$ commutes with every element of $\mathcal{S}_X$.
  - *Subcase (i): $P_t$ commutes with all of $\mathcal{S}_Z$.* If $\pm P_t \in \mathcal{S}_X$, then $\Pi_{P_t}(s_t) F_{t+1} \Pi_{P_t}(s_t)$ equals either $F_{t+1}$ (if $s_t P_t \in \mathcal{S}_X$) or $0$ (impossible since $F_1 = F(\vec{s}) \neq 0$). Otherwise, $s_t P_t$ is adjoined to $\mathcal{S}_X$, preserving the CSS structure.
  - *Subcase (ii): $P_t$ anticommutes with at least one generator of $\mathcal{S}_Z$.* By multiplying every other anticommuting generator of $\mathcal{S}_Z$ by one chosen anticommuting generator $g_1 \in \mathcal{S}_Z$, we obtain a basis $\{g_1, g_2, \dots, g_d\}$ of $\mathcal{S}_Z$ (all still signed $Z$-type!) in which only $g_1$ anticommutes with $P_t$. Writing $\Pi_{\mathcal{S}_Z} = \frac{I + g_1}{2} \Pi_{\mathcal{S}'_Z}$ where $\mathcal{S}'_Z = \langle g_2, \dots, g_d \rangle$ commutes with $P_t$, we compute
    $$\Pi_{P_t}(s_t) \frac{I + g_1}{2} \Pi_{P_t}(s_t) = \frac{1}{2} \Pi_{P_t}(s_t)^2 + \frac{1}{2} \Pi_{P_t}(s_t) g_1 \Pi_{P_t}(s_t) = \frac{1}{2} \Pi_{P_t}(s_t),$$
    because $\Pi_{P_t}(s_t) g_1 = g_1 \Pi_{P_t}(-s_t)$ and $\Pi_{P_t}(-s_t) \Pi_{P_t}(s_t) = 0$. Hence $F_t = \frac{\lambda}{2} \Pi_{\langle \mathcal{S}_X, s_t P_t \rangle} \Pi_{\mathcal{S}'_Z}$, which is again a nonzero scalar multiple of a CSS stabilizer projector.

At $t = 1$, uniqueness of the stabilizer group of a nonzero stabilizer projector implies $\langle \mu_1(\vec{s}) M_1, \dots, \mu_k(\vec{s}) M_k \rangle = \mathcal{S}_X^{(1)} \times \mathcal{S}_Z^{(1)}$. Stripping the signs from a minimal generating set of $\mathcal{S}_X^{(1)}$ and $\mathcal{S}_Z^{(1)}$ gives $A_1, \dots, A_{k_X} \in \{I, X\}^{\otimes m}$ and $B_1, \dots, B_{k_Z} \in \{I, Z\}^{\otimes m}$ with $k_X + k_Z = k$ and $A_i B_j = B_j A_i$. $\square$

### Proof of Theorem 1
Apply Lemma 1.2 to $\mathbf{P} = (P_1, \dots, P_L) \in \mathcal{P}_{\mathrm{XZ}}(m)^L$ to obtain $\{M_1, \dots, M_k\}$, $r$, and the $\mathbb{F}_2$-affine forms $\ell_1, \dots, \ell_L$. Writing the symplectic matrix $[X_M \mid Z_M] \in \mathbb{F}_2^{k \times 2m}$ of $M_1, \dots, M_k$, Lemma 1.3 guarantees that $\dim \ker(Z_M^T) + \dim \ker(X_M^T) = k$. Computing bases of $\ker(Z_M^T)$ and $\ker(X_M^T)$ by $\mathbb{F}_2$ Gaussian elimination in $O(k^2 m)$ time produces an invertible change-of-basis matrix $B \in \mathrm{GL}_k(\mathbb{F}_2)$ converting $\{M_1, \dots, M_k\}$ into positive-sign CSS generators $\{A_1, \dots, A_{k_X}, B_1, \dots, B_{k_Z}\}$ with $A_i \in \{I, X\}^{\otimes m}$, $B_j \in \{I, Z\}^{\otimes m}$, $A_i B_j = B_j A_i$, and $k_X + k_Z = k \le m$. Because each $M_j$ is $\pm 1$ times a fixed product of these commuting CSS generators, each $\hat{\mu}_j$ is a fixed $\mathbb{F}_2$-affine function of the CSS outcome bits $(a, b) \in \mathbb{F}_2^{k_X} \times \mathbb{F}_2^{k_Z}$. Substituting into $\ell_t(\hat{\mu}, c)$ yields fixed $\mathbb{F}_2$-affine maps $\tilde{\ell}_t(a, b, c)$ generating $(s_1, \dots, s_L)$ with the exact distribution $\Pr_{\mathbf{P}}$.

Finally, for decision classes, the uniform classical postprocessor can simulate the $r$ fair coins using $r$ independent auxiliary $|H\rangle$ qubits measured in $Z$ and von Neumann extraction—or even more directly, in the $\mathsf{NA\text{-}CSS\text{-}PBC}$ model, measuring $Z$ on $32(r + n)$ extra $|H\rangle$ ancillas arranged into $16(r + n)$ pairs and applying von Neumann extraction per pair (each pair succeeding independently with exact probability $2p(1-p) = 2\sin^2(\pi/8)\cos^2(\pi/8) = 1/4$) produces at least $r$ exact i.i.d. uniform bits except with Chernoff failure probability $\le e^{-(r+n)/2} \le 2^{-\Omega(n)}$ (which shifts decision error by at most $2^{-\Omega(n)}$, absorbed by standard majority amplification). Conversely, $\mathsf{NA\text{-}CSS\text{-}PBC} \subseteq \mathsf{NA\text{-}XZ\text{-}PBC}$ trivially. Thus $\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{NA\text{-}CSS\text{-}PBC}$. $\square$

---

## 3. Theorem 2: Purely-CNOT Diagonalization & Strictly Depth-5 Quantum Compilation

We next show that every commuting CSS stabilizer measurement on $|H\rangle^{\otimes m}$ can be diagonalized solely by CNOT gates and weakly simulated by a **single depth-5 quantum circuit** of 1- and 2-qubit gates plus classical polynomial-time postprocessing.

### Lemma 2.1 (Purely-CNOT CSS Diagonalizer)
Let $H_X \in \mathbb{F}_2^{k_X \times m}$ and $H_Z \in \mathbb{F}_2^{k_Z \times m}$ have full row ranks $k_X, k_Z$ and satisfy $H_X H_Z^T = 0 \pmod 2$, representing commuting CSS generators $A_i = X(r_i)$ ($i = 1, \dots, k_X$) and $B_j = Z(s_j)$ ($j = 1, \dots, k_Z$). Then there exists $M \in \mathrm{GL}_m(\mathbb{F}_2)$, computable in deterministic $O(m^3)$ classical time and realized by a circuit $U_M$ of at most $O(m^2)$ CNOT gates acting as $U_M |x\rangle = |M x\rangle$, such that
$$U_M A_i U_M^\dagger = X_i \quad (1 \le i \le k_X), \qquad U_M B_j U_M^\dagger = Z_{k_X + j} \quad (1 \le j \le k_Z).$$

*Proof.*
For any $M \in \mathrm{GL}_m(\mathbb{F}_2)$, the CNOT unitary $U_M : |x\rangle \mapsto |M x\rangle$ satisfies $U_M X(r) U_M^\dagger = X(M r)$ and $U_M Z(s) U_M^\dagger = Z(M^{-T} s)$. Extend the $k_X$ linearly independent columns of $H_X^T$ to a basis of $\mathbb{F}_2^m$, forming $N \in \mathrm{GL}_m(\mathbb{F}_2)$, and set $M_1 := N^{-1}$. Then $M_1 H_X^T = [I_{k_X}; 0]$. Because $H_Z H_X^T = 0$, the matrix $H_Z N = H_Z M_1^{-1}$ vanishes on its first $k_X$ columns, so $H_Z M_1^{-1} = [0_{k_Z \times k_X} \mid W]$ where $W \in \mathbb{F}_2^{k_Z \times (m - k_X)}$ has full row rank $k_Z$. Extend the rows of $W$ to an invertible matrix $Q \in \mathrm{GL}_{m - k_X}(\mathbb{F}_2)$, and define $R := I_{k_X} \oplus Q \in \mathrm{GL}_m(\mathbb{F}_2)$ and $M := R M_1 \in \mathrm{GL}_m(\mathbb{F}_2)$. Then
$$M H_X^T = R [I_{k_X}; 0] = [I_{k_X}; 0], \qquad H_Z M^{-1} = [0 \mid W] (I_{k_X} \oplus Q^{-1}) = [0 \mid I_{k_Z} \mid 0],$$
so $M r_i = e_i$ and $M^{-T} s_j = (s_j^T M^{-1})^T = e_{k_X + j}$. Gaussian elimination over $\mathbb{F}_2$ (using 3 CNOTs per row swap and 1 CNOT per row addition) decomposes $M$ into at most $O(m^2)$ CNOT gates. $\square$

### Proof of Theorem 2 (Depth-5 Parallel Bell-Pair Teleportation & Unconditional Inclusion Chain)
Let $U_M = G_D \cdots G_1$ be any decomposition of the CNOT circuit $U_M$ of Lemma 2.1 into $D \le O(m^2)$ layers of disjoint CNOT gates on $m$ qubits (trivially $D \le \#\text{gates} = O(m^2)$, or $D = O(m)$ via standard CNOT parallelization). Introduce $2 m D + m$ qubits initialized in $|0\rangle^{\otimes (2mD+m)}$, arranged as:
- Register $R_0$ ($m$ qubits),
- $D$ Bell-pair registers $(L_\ell, R_\ell)$ ($\ell = 1, \dots, D$, each of $m + m$ qubits).

Execute the following **strictly 5-layer** quantum circuit of disjoint 1- and 2-qubit gates:
- **Layer 1 (1-qubit):** Apply $R_Y(\pi/4) = \begin{pmatrix} \cos\frac{\pi}{8} & -\sin\frac{\pi}{8} \\ \sin\frac{\pi}{8} & \cos\frac{\pi}{8} \end{pmatrix}$ to each qubit of $R_0$ (preparing $|H\rangle^{\otimes m}$), and apply $H$ to every qubit of $L_1, \dots, L_D$.
- **Layer 2 (2-qubit):** For each $\ell \in \{1, \dots, D\}$ and $q \in \{1, \dots, m\}$, apply $\mathrm{CNOT}(L_{\ell, q} \to R_{\ell, q})$ (preparing $m$ Bell pairs $|\Phi^+\rangle^{\otimes m}$ between $L_\ell$ and $R_\ell$).
- **Layer 3 (2-qubit):** In parallel for each $\ell = 1, \dots, D$, apply the single disjoint CNOT layer $G_\ell$ to register $R_{\ell - 1}$.
- **Layer 4 (2-qubit):** In parallel for each $\ell = 1, \dots, D$ and $q = 1, \dots, m$, apply $\mathrm{CNOT}(R_{\ell - 1, q} \to L_{\ell, q})$ (first half of Bell-basis measurement teleporting the output of $G_\ell$ from $R_{\ell-1}$ into $R_\ell$).
- **Layer 5 (1-qubit):** Apply $H$ to every qubit of $R_0, R_1, \dots, R_{D-1}$ (completing Bell-basis measurements), and apply $H$ to qubits $1, \dots, k_X$ of the final register $R_D$ (rotating $X_1, \dots, X_{k_X}$ into computational-basis $Z$ measurements).
- **Readout:** Measure all $2mD + m$ qubits in the computational ($Z$) basis.

Every layer acts on strictly disjoint 1- and 2-qubit blocks, so the entire circuit belongs to $\mathsf{QNC}_5$ (following the strict layered 1- and 2-qubit gate model of Chia, Chung, and Lai, `arXiv:1909.10303`, Definition 3.4). For each $\ell \in \{1, \dots, D\}$, the Bell measurement on $(R_{\ell-1}, L_\ell)$ yields outcomes $(z^{(\ell)}, x^{(\ell)}) \in \mathbb{F}_2^m \times \mathbb{F}_2^m$ and teleports $G_\ell$ onto $R_\ell$ with the known Pauli byproduct $E_\ell = X(x^{(\ell)}) Z(z^{(\ell)})$. Because every subsequent layer $G_{\ell+1}, \dots, G_D$ is a CNOT layer (Clifford and CSS-preserving!), commuting all byproducts $E_1, \dots, E_D$ forward to $R_D$ produces a final Pauli $X(x_{\mathrm{tot}}) Z(z_{\mathrm{tot}})$ whose exponents $(x_{\mathrm{tot}}, z_{\mathrm{tot}})$ are $\mathbb{F}_2$-linear functions of $\{x^{(\ell)}, z^{(\ell)}\}$ computable in deterministic $O(m^2 D)$ classical time. XORing the measured bits of $R_D$ on qubits $1, \dots, k_X$ with $z_{\mathrm{tot}, 1..k_X}$ and on qubits $k_X + 1, \dots, k_X + k_Z$ with $x_{\mathrm{tot}, k_X+1..k_X+k_Z}$ recovers the **exact** joint outcome distribution $(a, b)$ of measuring $\mathcal{G}$ on $|H\rangle^{\otimes m}$!

Combining this with:
- **$\mathsf{BPP} \subseteq \mathsf{NA\text{-}XZ\text{-}PBC}$:** Given any $\mathsf{BPP}$ machine using $r = \mathrm{poly}(n)$ random bits, prepare $|H\rangle^{\otimes r}$ and measure the fixed list $Z_1, X_1, Z_2, X_2, \dots, Z_r, X_r \in \mathcal{P}_{\mathrm{XZ}}(r)$. Since $X_i$ anticommutes with $Z_i$, Lemma 1.1 guarantees that the $X$-measurement outcomes $(s_2, s_4, \dots, s_{2r}) \in \{\pm 1\}^r$ are **exact i.i.d. uniform random bits**, which the uniform polynomial-time classical postprocessor feeds directly into the $\mathsf{BPP}$ machine;
- **$\mathsf{NA\text{-}CSS\text{-}PBC} \subseteq \mathsf{CM}$:** Since $|H\rangle = e^{-i\pi/8} S H |A\rangle$ (up to global phase) where $|A\rangle = (|0\rangle + e^{i\pi/4}|1\rangle)/\sqrt{2}$, applying $(H^{\otimes k_X} \otimes I_{m-k_X}) U_M (SH)^{\otimes m}$ to $|A\rangle^{\otimes m}$ and measuring the first $k_X + k_Z$ qubits in the $Z$-basis is a Clifford Magic ($\mathrm{CM}$) circuit in the sense of Yoganathan, Jozsa, and Strelchuk (`arXiv:1806.03200`, Sec. 4); and
- **$\mathsf{CM} \subseteq \mathsf{P}^{\mathsf{QNC}_d[1]}$:** Independently, Yoganathan, Jozsa, and Strelchuk (`arXiv:1806.03200`, Theorem 4.1) showed every $\mathrm{CM}$ circuit compiles to depth-1 MBQC on a 2D cluster state (constant quantum depth $d = O(1)$), and our parallel Bell-teleportation construction establishes the explicit bound $d = 5$ directly for $\mathsf{NA\text{-}XZ\text{-}PBC}$ (which also sits inside both $\mathsf{BQNC}_5^{\mathsf{BPP}}$ and $\mathsf{BPP}^{\mathsf{BQNC}_5}$ in the notation of `arXiv:1909.10303`, Definitions 3.7 and 3.9);

we obtain the unconditional inclusion chain
$$\mathsf{BPP} \;\subseteq\; \mathsf{NA\text{-}XZ\text{-}PBC} \;=\; \mathsf{NA\text{-}CSS\text{-}PBC} \;\subseteq\; \mathsf{CM} \;\subseteq\; \mathsf{P}^{\mathsf{QNC}_5[1]} \;\subseteq\; \mathsf{BQNC}_5^{\mathsf{BPP}} \cap \mathsf{BPP}^{\mathsf{BQNC}_5} \;\subseteq\; \mathsf{BQP}. \qquad \square$$

---

## 4. Theorem 3: Dual Complexity-Theoretic Obstruction for `PC-012179`

From the unconditional sandwich of Theorem 2, both potential unconditional resolutions of `PC-012179` run directly into major open problems in complexity theory:

1. **Obstruction to an Unconditional Negative Answer ($\mathsf{NA\text{-}XZ\text{-}PBC} \neq \mathsf{BQP}$).**
   Because $\mathsf{BPP} \subseteq \mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{BQP}$ holds unconditionally,
   $$\mathsf{NA\text{-}XZ\text{-}PBC} \subsetneq \mathsf{BQP} \implies \mathsf{BPP} \subsetneq \mathsf{BQP} \implies \mathsf{P} \neq \mathsf{PSPACE}.$$
   Thus no unconditional negative resolution of `PC-012179` is possible without first unconditionally separating $\mathsf{BPP}$ from $\mathsf{BQP}$.

2. **Obstruction to a Positive Answer ($\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{BQP}$) & Conditional Negative Answer.**
   Conversely, if $\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{BQP}$, then Theorem 2 forces the complete collapse of quantum circuit depth to constant depth 5:
   $$\mathsf{BQP} = \mathsf{NA\text{-}CSS\text{-}PBC} = \mathsf{CM} = \mathsf{P}^{\mathsf{QNC}_5[1]} = \mathsf{BQNC}_5^{\mathsf{BPP}} = \mathsf{BPP}^{\mathsf{BQNC}_5} = \mathsf{BQNC}^{\mathsf{BPP}} = \mathsf{BPP}^{\mathsf{BQNC}}.$$
   In particular, this implies Jozsa's conjecture ($\mathsf{BQP} = \mathsf{BQNC}^{\mathsf{BPP}}$) and Aaronson's collapse ($\mathsf{BQP} = \mathsf{BPP}^{\mathsf{BQNC}}$) in a far stronger form (a single depth-5 quantum execution rather than polylogarithmic depth or polynomially many adaptive calls). However, Chia, Chung, and Lai (`arXiv:1909.10303`, Theorem 7.4, Corollary 7.6, Theorem 8.10, and Corollary 8.12) proved that there exists a decision oracle $\mathcal{O}$ (the $d$-shuffling Simon oracle) and a language $\mathcal{L}(\mathcal{O})$ such that
   $$\mathcal{L}(\mathcal{O}) \in \mathsf{BQP}^{\mathcal{O}}, \qquad \mathcal{L}(\mathcal{O}) \notin (\mathsf{BQNC}^{\mathsf{BPP}})^{\mathcal{O}} \cup (\mathsf{BPP}^{\mathsf{BQNC}})^{\mathcal{O}}$$
   (even if unbounded fanout gates are permitted; `arXiv:1909.10303`, Sec. 1 footnote). Consequently:
   - No relativizing or black-box gate-by-gate circuit simulation (such as the adaptive PBC reduction of Bravyi, Smith, and Smolin, `arXiv:1506.01396`, Sec. I Theorem 2 / Sec. V) can prove $\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{BQP}$.
   - **Conditional Verdict:** Because only an oracle separation (`arXiv:1909.10303`) is known and $\mathsf{BQP} \not\subseteq \mathsf{BPP}^{\mathsf{BQNC}}$ is the negation of Jozsa's open conjecture, `PC-012179` remains open unconditionally. Combining our proved containment $\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ with the unproven hypothesis $\mathsf{BQP} \not\subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ (or $\mathsf{BQP} \not\subseteq \mathsf{BPP}^{\mathsf{BQNC}}$) gives a **conditional NO**: under that unproven hypothesis, nonadaptive $X$- and $Z$-type Pauli-based computation on $|H\rangle^{\otimes m}$ is strictly weaker than $\mathsf{BQP}$.

---

## 5. Theorem 4: Coding-Theoretic Distribution, Rebit-Wigner POVM Separation, and Postselected Universality ($\mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{PP}$)

To complete the characterization of `PC-012179`—and explain why its classical simulation remains hard despite collapsing to CSS measurements—we derive the exact outcome distribution and establish postselected universality.

### Proposition 4.1 (Exact Coding-Theoretic / BSC-QSample-Fourier Formula)
Let $\mathcal{G} = \langle X(r_1), \dots, X(r_{k_X}), Z(s_1), \dots, Z(s_{k_Z}) \rangle$ be a commuting CSS stabilizer group with generator matrices $H_X \in \mathbb{F}_2^{k_X \times m}$ and $H_Z \in \mathbb{F}_2^{k_Z \times m}$ ($H_X H_Z^T = 0 \pmod 2$). Let $C := \mathrm{row}(H_X) \subseteq \ker(H_Z)$ and $\mathcal{A}_b := \{x \in \mathbb{F}_2^m : H_Z x = b\}$. Then the probability of observing eigenvalues $(-1)^{a_i}$ for $X(r_i)$ ($a \in \mathbb{F}_2^{k_X}$) and $(-1)^{b_j}$ for $Z(s_j)$ ($b \in \mathbb{F}_2^{k_Z}$) on $|H\rangle^{\otimes m}$ is
$$\Pr(a, b) = \frac{\alpha^{2m}}{2^{k_X}} \sum_{y \in \mathcal{A}_b / C} \left( \sum_{u \in \mathbb{F}_2^{k_X}} (-1)^{a \cdot u} \, \theta^{|y \oplus H_X^T u|} \right)^2, \qquad \alpha = \cos(\pi/8), \quad \theta = \tan(\pi/8) = \sqrt{2} - 1,$$
where $|\cdot|$ denotes Hamming weight and the outer sum runs over one coset representative $y$ per coset in $\mathcal{A}_b / C$.

*Proof.*
Projecting $|H\rangle^{\otimes m} = \sum_{x \in \mathbb{F}_2^m} \alpha^{m - |x|} \beta^{|x|} |x\rangle$ onto the $Z$-syndrome eigenspace $H_Z x = b$ yields $|\psi_b\rangle = \alpha^m \sum_{x \in \mathcal{A}_b} \theta^{|x|} |x\rangle$. Applying the $X$-syndrome projector $\Pi_X(a) = 2^{-k_X} \sum_{u \in \mathbb{F}_2^{k_X}} (-1)^{a \cdot u} X(H_X^T u)$ acts independently on each coset $y + C \subseteq \mathcal{A}_b$ (since $H_Z H_X^T = 0$). For each $z = y \oplus H_X^T v \in y + C$, the coefficient of $|z\rangle$ in $\Pi_X(a) |\psi_b\rangle$ is
$$\frac{\alpha^m}{2^{k_X}} \sum_{u \in \mathbb{F}_2^{k_X}} (-1)^{a \cdot u} \theta^{|y \oplus H_X^T(v \oplus u)|} = (-1)^{a \cdot v} \frac{\alpha^m}{2^{k_X}} \sum_{u' \in \mathbb{F}_2^{k_X}} (-1)^{a \cdot u'} \theta^{|y \oplus H_X^T u'|}.$$
All $2^{k_X}$ basis states in the coset $y + C$ have identical squared amplitude; summing over $v \in \mathbb{F}_2^{k_X}$ and over cosets $y \in \mathcal{A}_b / C$ yields the claimed identity. $\square$

*Operational interpretation.* Marginalizing over $a$ via Parseval's identity gives $\Pr(b) = \sum_{x \in \mathcal{A}_b} (1 - p)^{m - |x|} p^{|x|}$ with $p = \sin^2(\pi/8) = (2 - \sqrt{2})/4$, i.e. the syndrome distribution of an i.i.d. $\mathrm{BSC}(p)$ error vector. Conditioned on the full coset representative $y$, $\Pr(a \mid y)$ is the exact Hadamard power spectrum of the square-root posterior $\psi_y(u) \propto \sqrt{\Pr_{\mathrm{BSC}(p)}(y \oplus H_X^T u)}$ over codewords of $C$.

### Proposition 4.2 (Strict POVM Separation from General Clifford Magic via Rebit Wigner Functions)
By Lemmas 1.1–1.3 (Theorem 1), every POVM element $F(\vec{s}) = 2^{-r} \Pi_{\mathcal{G}}(a, b)$ of any $\mathrm{NA\text{-}XZ\text{-}PBC}$ is a non-negative scalar multiple of a CSS stabilizer projector. By Delfosse, Guerin, Bian, and Raussendorf (`arXiv:1409.5170`, Lemma 2 and Theorem 1—the discrete Hudson's theorem for rebits), every CSS stabilizer projector has a **non-negative** rebit Wigner function $W_{F(\vec{s})}(\mathbf{u}) \ge 0$ for all $\mathbf{u} \in \mathbb{Z}_2^{2m}$. By contrast, general $\mathrm{CM}$ circuits on $|H\rangle^{\otimes m}$ include non-CSS real stabilizer measurements whose POVM elements have strictly negative rebit Wigner functions—for example, the 3-qubit triangle graph state $|K_3\rangle$ with stabilizers $\langle X_1 Z_2 Z_3, Z_1 X_2 Z_3, Z_1 Z_2 X_3 \rangle$ has $\min_{\mathbf{u}} W_{|K_3\rangle}(\mathbf{u}) = -1/16 < 0$. Hence $\mathrm{NA\text{-}XZ\text{-}PBC}$ has a strictly smaller POVM family than general $\mathrm{CM}$ on the same number of qubits.

### Theorem 4 (Postselected Universality and PH-Collapse Sampling Hardness of $\mathrm{NA\text{-}XZ\text{-}PBC}$)
Even restricted to commuting CSS measurements on $|H\rangle^{\otimes m}$ (where every POVM element is Wigner-non-negative), postselection elevates the model to $\mathsf{PP} = \mathsf{PostBQP}$:
$$\mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{PostBQP} = \mathsf{PP}.$$
Consequently:
1. Strong classical simulation of $\mathrm{NA\text{-}XZ\text{-}PBC}$ is $\#\mathsf{P}$-hard.
2. If uniform families of $\mathrm{NA\text{-}XZ\text{-}PBC}$ (or even $\mathrm{NA\text{-}CSS\text{-}PBC}$) circuits can be weakly classically simulated up to any constant multiplicative error $c \ge 1$ (in particular $1 \le c < \sqrt{2}$), then $\mathsf{PostBPP} = \mathsf{PP}$ and the Polynomial Hierarchy collapses to its third level ($\mathsf{PH} = \Delta_3^p$).

*Proof.*
Clearly $\mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} \subseteq \mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{PostBQP} = \mathsf{PP}$ (Aaronson, 2005; cf. `arXiv:1005.1407`, Sec. 3.1). We prove $\mathsf{PP} \subseteq \mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC}$ directly.

Let $L \in \mathsf{PP}$. For each input $w \in \{0, 1\}^n$, there is a polynomial-time constructible Boolean circuit $f_w : \{0, 1\}^{n'} \to \{0, 1\}$ ($n' = \mathrm{poly}(n)$) such that $w \in L \iff \#\{v : f_w(v) = 1\} < 2^{n'-1}$, i.e., $\Delta_f := \sum_{v \in \{0, 1\}^{n'}} (-1)^{f_w(v)} \ge 2$ if $w \in L$ and $\Delta_f \le 0$ if $w \notin L$ (since $\Delta_f$ is always even). To eliminate the $\Delta_f = 0$ boundary, form the $(n' + 2)$-bit Boolean circuit $F_w(v_0, v'_0, v)$ outputting $f_w(v)$ when $v_0 = 0$; $v_1$ when $(v_0, v'_0) = (1, 1)$; and $v_1$ except flipped to $1$ on $v = 0^{n'}$ when $(v_0, v'_0) = (1, 0)$. Then
$$\Delta_F := \sum_{z \in \{0, 1\}^{n'+2}} (-1)^{F_w(z)} = 2 \Delta_f - 2 \implies \begin{cases} \Delta_F \ge +2 & \text{if } w \in L, \\ \Delta_F \le -2 & \text{if } w \notin L. \end{cases}$$
Express $F_w$ using $G = \mathrm{poly}(n)$ binary AND gates (with arbitrary affine/NOT inputs) and ensure every input bit $z_i$ enters at least one gate (e.g., via $z_i \wedge z_i$), with final output wire $w_G = F_w(z)$.

**Step 1 (4-Column Linear-Code AND-Gate Gadget).**
For any Boolean gate $w = \ell_1 \wedge \ell_2$ (where $\ell_1, \ell_2$ are $\mathbb{F}_2$-affine forms of earlier variables), introduce the four binary affine expressions
$$E_0 = w, \qquad E_1 = \ell_1 \oplus w, \qquad E_2 = \ell_2 \oplus w, \qquad E_3 = \ell_1 \oplus \ell_2 \oplus w \oplus 1.$$
Direct case inspection over all 8 values of $(\ell_1, \ell_2, w) \in \{0, 1\}^3$ gives the exact Hamming-weight identity
$$E_0 + E_1 + E_2 + E_3 = \begin{cases} 1 & \text{if } w = \ell_1 \wedge \ell_2, \\ 3 & \text{if } w \neq \ell_1 \wedge \ell_2. \end{cases}$$
(Notice this holds even when $\ell_1 = \ell_2$, where the 4 columns still span both $w$ and $\ell_1$.)

**Step 2 (Scale-Sweep CSS Block $j$).**
Let $M_{\max} := \lceil (n' + 2) / \log_2(1/\theta) \rceil + 1 = O(n')$ and $R := n' + G + 6$. For each integer $j \in \{0, 1, \dots, M_{\max}\}$, define a maximal commuting CSS code $(H_X^{(j)}, H_Z^{(j)})$ with $k_X = (n' + 2) + G + 2$ variables $u = (u_0, z_1, \dots, z_{n'+2}, w_1, \dots, w_G, w_{\mathrm{out}})$ and $m_j = 4(G + 1)R + j$ qubits:
- For each of the $G$ AND gates of $F_w$, include $R$ copies of its 4 columns $(E_0, E_1, E_2, E_3)$ (encoding the linear part in the columns of $H_X^{(j)}$ and the constant offset bit in the target vector $x_0^{(j)} \in \mathbb{F}_2^{m_j}$).
- For the gating wire $w_{\mathrm{out}} = u_0 \wedge w_G$, include $R$ copies of its 4 columns.
- Include $j$ copies of the column $u_0 \oplus 1$ (linear vector $e_{u_0}$ in $H_X^{(j)}$, offset bit $1$ in $x_0^{(j)}$).

Because the $E_0 = w$ and $E_1 = \ell_1 \oplus w$ columns span every variable, $H_X^{(j)}$ has full row rank $k_X$. Let $H_Z^{(j)} \in \mathbb{F}_2^{(m_j - k_X) \times m_j}$ be a parity-check matrix for $C_j = \mathrm{row}(H_X^{(j)})$ (so $H_X^{(j)} (H_Z^{(j)})^T = 0$ and $k_X + k_Z = m_j$). Postselect the $Z$-syndrome to $b^{(j)} := H_Z^{(j)} x_0^{(j)}$ (so $\mathcal{A}_{b^{(j)}} = x_0^{(j)} + C_j$, a single coset) and postselect all $X$-syndrome bits except $a_{0, j}$ to $a_{\ge 1} = (0, \dots, 0, 1)$ (putting sign $(-1)^{w_{\mathrm{out}}}$ on every term, leaving $a_{0, j}$ unpostselected).

By Proposition 4.1, for $a_{0, j} \in \{0, 1\}$,
$$\Pr(a_{0, j}, a_{\ge 1}, b^{(j)}) = \frac{\alpha^{2 m_j}}{2^{k_X}} \bigl(S_{0, j} + (-1)^{a_{0, j}} S_{1, j}\bigr)^2,$$
where $S_{0, j}$ (resp. $S_{1, j}$) is the sub-sum over $u_0 = 0$ (resp. $u_0 = 1$). Because the $j$ scale-sweep columns contribute weight $j$ to every $u_0 = 0$ assignment and weight $0$ to every $u_0 = 1$ assignment:
- On $u_0 = 0$: every valid assignment has $w_{\mathrm{out}} = 0 \wedge F_w(z) = 0$ and weight $(G + 1)R + j$, while every invalid assignment has weight $\ge (G + 3)R + j$. Thus
  $$S_{0, j} = \theta^j \theta^{(G+1)R} \bigl(2^{n'+2} + \varepsilon_0\bigr), \qquad |\varepsilon_0| \le 2^{n'+G+3} \theta^{2R} < 2^{n'+G+3} \cdot 4^{-(n'+G+6)} = 2^{-(n'+G+9)} < 2^{-9},$$
  since $\theta^2 = 3 - 2\sqrt{2} < 1/4$.
- On $u_0 = 1$: every valid assignment has $w_{\mathrm{out}} = F_w(z)$ and weight $(G + 1)R$, while every invalid assignment has weight $\ge (G + 3)R$. Thus
  $$S_{1, j} = \theta^{(G+1)R} \bigl(\Delta_F + \varepsilon_1\bigr), \qquad |\varepsilon_1| < 2^{-9}.$$

Since $S_{0, j} > 0$ strictly, the postselection probability is strictly positive: $\Pr(a_{\ge 1}, b^{(j)}) = 2 \alpha^{2 m_j} 2^{-k_X} (S_{0, j}^2 + S_{1, j}^2) > 0$. The conditional probability of $a_{0, j} = 0$ is
$$p_j := \Pr(a_{0, j} = 0 \mid a_{\ge 1}, b^{(j)}) = \frac{(S_{0, j} + S_{1, j})^2}{(S_{0, j} + S_{1, j})^2 + (S_{0, j} - S_{1, j})^2} = \frac{1}{2} + \frac{S_{0, j} S_{1, j}}{S_{0, j}^2 + S_{1, j}^2}.$$
Because $|\Delta_F| \ge 2$ and $|\varepsilon_1| < 2^{-9}$, $\mathrm{sign}(S_{1, j}) = \mathrm{sign}(\Delta_F)$ for **all** $j \in \{0, \dots, M_{\max}\}$. Moreover, as $\theta^j \cdot 2^{n'+2}$ decreases geometrically by factor $\theta$ from $2^{n'+2}$ to $< 2$, there exists $j^* \in \{0, \dots, M_{\max}\}$ such that $\theta |\Delta_F| \le \theta^{j^*} 2^{n'+2} \le |\Delta_F|$. Letting $\lambda := |S_{0, j^*} / S_{1, j^*}| \in [0.99 \theta, 1.01]$, we obtain
$$\frac{(1 + \lambda)^2}{(1 + \lambda)^2 + (1 - \lambda)^2} \ge \frac{(1 + 0.99\theta)^2}{(1 + 0.99\theta)^2 + (1 - 0.99\theta)^2} > 0.851,$$
where the exact threshold at $\lambda = \theta = \sqrt{2} - 1$ is $\frac{(1+\theta)^2}{(1+\theta)^2 + (1-\theta)^2} = \frac{2+\sqrt{2}}{4} = \cos^2(\pi/8) \approx 0.85355$. Thus:
- If $w \in L$ ($\Delta_F \ge +2$): $p_j > 1/2$ for all $j$, and $p_{j^*} > 0.85$.
- If $w \notin L$ ($\Delta_F \le -2$): $p_j < 1/2$ for all $j$, and $p_{j^*} < 0.15$.

**Step 3 (Single Postselected CSS Computation & Classical Postprocessing).**
Take the tensor product of $K := 25(n + \lceil \ln(M_{\max} + 2) \rceil) = O(n)$ independent copies of each block $j = 0, \dots, M_{\max}$ (total qubit count $m_{\mathrm{tot}} = K \sum_{j=0}^{M_{\max}} m_j = \mathrm{poly}(n)$, all pairwise commuting CSS generators). Postselect all $(a_{\ge 1}, b)$ bits across all blocks, leaving the $(M_{\max} + 1) K$ output bits $\{a_{0, j, r}\}$. Let $\hat{p}_j := \frac{1}{K} \sum_{r=1}^K \mathbb{1}[a_{0, j, r} = 0]$, and let the classical postprocessor output
$$\xi := \mathbb{1}\bigl[\max_j \hat{p}_j + \min_j \hat{p}_j > 1\bigr].$$
By Hoeffding's inequality and a union bound, if $w \in L$, then $\Pr[\hat{p}_{j^*} \le 0.70 \text{ or } \exists j\, \hat{p}_j \le 0.35] \le (M_{\max} + 2) e^{-2 K (0.15)^2} = (M_{\max} + 2) e^{-0.045 K} \le 2^{-n}$; when neither event occurs, $\max_j \hat{p}_j + \min_j \hat{p}_j > 1.05 > 1$, so $\xi = 1$. Symmetrically, if $w \notin L$, $\Pr[\xi = 1 \mid \mathrm{post}] \le 2^{-n}$. Hence $L \in \mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC}$ with error probability $\epsilon \le 2^{-n}$, establishing $\mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{PostBQP} = \mathsf{PP}$.

**Step 4 (Strong and Weak Classical Simulation Hardness).**
Strong simulation of $\mathrm{NA\text{-}CSS\text{-}PBC}$ computes $\Pr(a_0 = 0, a_{\ge 1}, b)$ and $\Pr(a_0 = 1, a_{\ge 1}, b)$ directly, which determines $\#\{v : f_w(v) = 1\}$ via binary search (or direct algebraic extraction from $S_{0,0} \pm S_{1,0}$), proving $\#\mathsf{P}$-hardness. For weak simulation, suppose a classical polynomial-time sampler reproduces every outcome probability of uniform $\mathrm{NA\text{-}CSS\text{-}PBC}$ families up to multiplicative factor $c \ge 1$. Summing over the postprocessed decision partition $\{\xi = 0\} \sqcup \{\xi = 1\}$ preserves multiplicative error $c$ on both joint events $(\xi = b, \mathcal{P} = p_0)$ and on $\mathcal{P} = p_0$, so the classical conditional error probability satisfies $\Pr_{\mathrm{cl}}[\xi \neq L(w) \mid \mathcal{P} = p_0] \le c^2 \epsilon \le c^2 2^{-n} < 1/3$ for sufficiently large $n$ (and for $1 \le c < \sqrt{2}$, directly matching `arXiv:1005.1407`, Theorem 2 and Corollary 1). Thus $\mathsf{PP} = \mathsf{PostBPP}$, and by Toda's theorem and $\mathsf{PostBPP} \subseteq \Delta_3^p$ (`arXiv:1005.1407`, Eq. (3) and Corollary 1), $\mathsf{PH} \subseteq \mathsf{P}^{\mathsf{PP}} = \mathsf{P}^{\mathsf{PostBPP}} \subseteq \Delta_3^p$. $\square$

---

## 6. Verified Sources Used

Every source cited above was directly opened and verified from its arXiv LaTeX source:
1. S. Bravyi, G. Smith, and J. A. Smolin, *Trading classical and quantum computational resources*, Phys. Rev. X **6**, 021043 (2016), `arXiv:1506.01396` (Sec. I Theorem 2 [labeled `thm:1` in v1 source], Sec. II discussion of nonadaptive $X$- and $Z$-type PBC and $|H\rangle$ mana $M = 2^{-1} + 2^{-1/2} \approx 1.207$, Sec. V anticommuting Clifford replacement).
2. M. Yoganathan, R. Jozsa, and S. Strelchuk, *Quantum advantage of unitary Clifford circuits with magic state inputs*, Proc. R. Soc. A **475**, 20180427 (2019), `arXiv:1806.03200` (Sec. 3 Theorems 3.1–3.2 and Lemmas 3.3–3.5; Sec. 4 CM circuits and Theorem 4.1 depth-1 MBQC; Sec. 5 Theorem 5.1 and Corollary 5.2).
3. N. Delfosse, P. Allard Guerin, J. Bian, and R. Raussendorf, *Wigner function negativity and contextuality in quantum computation on rebits*, Phys. Rev. X **5**, 021003 (2015), `arXiv:1409.5170` (Sec. II.D Lemma 1 on $G_{\mathrm{CSS}}$, Sec. IV.A Eqs. (11)–(13) rebit Wigner function, Sec. IV.B Theorem 1 discrete Hudson's theorem and Lemma 2).
4. M. J. Bremner, R. Jozsa, and D. J. Shepherd, *Classical simulation of commuting quantum computations implies collapse of the polynomial hierarchy*, Proc. R. Soc. A **467**, 459–472 (2011), `arXiv:1005.1407` (Sec. 3.1–3.2, Theorem 1, Theorem 2, and Corollary 1).
5. R. Jozsa and M. Van den Nest, *Classical simulation complexity of extended Clifford circuits*, Quant. Inf. Comp. **14**, 633–648 (2014), `arXiv:1305.6190` (Sec. 4, Theorems 1, 6, and 7).
6. N.-H. Chia, K.-M. Chung, and C.-Y. Lai, *On the need for large quantum depth*, STOC 2020, `arXiv:1909.10303` (Sec. 1 footnote and Sec. 3 Definitions 3.4, 3.7, 3.9; Sec. 7 Theorem 7.4 and Corollary 7.6 separating $\mathsf{BQP}^{\mathcal{O}}$ from $(\mathsf{BQNC}^{\mathsf{BPP}})^{\mathcal{O}}$; Sec. 8 Theorem 8.10 and Corollary 8.12 separating $\mathsf{BQP}^{\mathcal{O}}$ from $(\mathsf{BPP}^{\mathsf{BQNC}})^{\mathcal{O}}$).
