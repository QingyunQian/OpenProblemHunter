# Information-Theoretically Composable Coin-Toss Extension with Quantum Communication Is Impossible (On-Request Seed Model)

**Problem:** Physics Commons `PC-15468` (`PC-015468`) — *Information-theoretically composable coin-toss extension with quantum communication* (posed in C. Portmann and R. Renner, *Security in Quantum Cryptography*, Rev. Mod. Phys. **94**, 025008 (2022), `arXiv:2102.00021`, Section IV.C.2).  
**Answer:** **No — for an on-request seed available before any quantum communication (and for every fixed $m$, or arbitrary one-sided pre-communication, under synchronous both-requested seed release; two-sided pre-communication with growing $m$ under synchronous both-requested seed release remains open).** Specifically:
- In the standard Constructive Cryptography / Seiler–Maurer model $[CT_m \mid \leftrightarrow_Q]$ (or unfair $[CT'_m \mid \leftrightarrow_Q]$) where the $m$-bit seed is **available on request before any quantum communication**, quantum communication and arbitrary local quantum operations do not enable information-theoretically composable coin-toss extension: for all integers $n > m \ge 1$ and every quantum protocol (arbitrary round count, arbitrary Hilbert-space dimension, arbitrary entanglement, and arbitrary adaptive scheduling), the composable distinguishing advantage satisfies the universal bound
$$
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{4} \;\ge\; \frac{1}{8}.
$$
- In the strictly stronger **synchronous / both-requested seed model** $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ where the seed is released only after both parties ask for it, every quantum protocol satisfies $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$ (ruling out vanishing error for every fixed $m \ge 1$, and recovering $\varepsilon \ge 1/8$ at $m = 1$), and every protocol with one-sided quantum pre-communication satisfies the $m$-independent universal floor $\varepsilon \ge \frac{5 - \sqrt{15}}{20} \approx 0.05635$. However, when the seed is released only after both parties ask for it, **two-sided pre-communication with growing $m$ is not settled**, since $\frac{1 - 2^{-(n-m)}}{2^m + 2} \to 0$ as $m \to \infty$.

---

## 1. Main Results

We work in the Abstract / Constructive Cryptography framework of Maurer and Renner (2011) and Portmann and Renner (2022), instantiated with interactive quantum systems (quantum combs of Gutoski and Watrous 2007 and Chiribella, D'Ariano, and Perinotti 2009, as well as arbitrary separable Hilbert-space causal boxes of Portmann et al. 2017).

- **Theorem 1 (Main Impossibility Theorem — On-Request Seed Model $[CT_m \mid \leftrightarrow_Q]$).** For all integers $n > m \ge 1$ and every quantum protocol $\pi = (\alpha, \beta)$ constructing the ideal unfair $n$-bit coin-toss resource $CT'_n$ (with adversarial early-learning and delivery/delay/abort control, $\phi CT'_n \phi = CT_n$) from the available resource $[CT_m \mid \leftrightarrow_Q]$ (an ideal classical $m$-bit coin toss **available on request before any quantum communication**, in parallel with a bidirectional noiseless quantum channel) with correctness error $\varepsilon_{\mathrm{corr}}$, security error $\varepsilon_B$ against dishonest Bob, and security error $\varepsilon_A$ against dishonest Alice,
$$
\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \;\ge\; 1 - 2^{-(n-m)},
\qquad
\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2\varepsilon_A \;\ge\; 1 - 2^{-(n-m)}.
$$
In particular, $\varepsilon := \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$ satisfies
$$
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{4} \;\ge\; \frac{1}{8},
$$
independent of $m$, $n$, the number of rounds, and the Hilbert-space dimension of all messages and internal memories.

- **Corollary 1a (Unfair Assumed Resource $CT'_m$).** The exact same lower bounds hold if the assumed on-request $m$-bit coin-toss resource is an unfair/aborting resource $CT'_m$ ($\phi_m CT'_m \phi_m = CT_m$), since constructing $CT'_n$ from $[CT'_m \mid \leftrightarrow_Q]$ is strictly harder than from $[CT_m \mid \leftrightarrow_Q]$.

- **Corollary 1b ($p$-Biased Unfair Target Resource $CT'_{n,p}$ — Coin-Oblivious vs. Unrestricted Simulators).** Consider the $p$-biased unfair target resource $CT'_{n,p}$ ($p \in [0, 1]$), which samples $Y_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ and an independent bias coin $B \sim \operatorname{Bernoulli}(p)$: when $B = 0$ the dishonest party has only delivery/delay/abort control, whereas when $B = 1$ it may overwrite the honest party's output with any string of its choice.
  1. **Part I (Coin-oblivious seed simulators, all $p \in [0, 1)$):** If a simulator $\sigma$ (resp. $\tau$) does not learn its bias coin $B_L$ (resp. $B_R$) before answering the initial `get_seed` request (equivalently, $X \perp B_L$, resp. $X' \perp B_R$), then
     $$
     \varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \;\ge\; (1 - p)^2 \bigl(1 - 2^{-(n-m)}\bigr)
     \qquad\text{(resp. with $\varepsilon_A, \varepsilon_B$ swapped)},
     $$
     and hence $\varepsilon \ge \frac{(1 - p)^2 (1 - 2^{-(n-m)})}{4} \ge \frac{(1 - p)^2}{8}$ for all $p \in [0, 1)$.
  2. **Part II (Unrestricted simulators — exact threshold at $p = 1/2$):** If simulators are **unrestricted** and may inspect their bias coin before answering `get_seed`, the $(1 - p)^2$ bound fails at $p = 1/2$ (setting $X = B_L$ and $X' = 1 - B_R$ yields $B_L = 1 - B_R$ identically, so $\Pr[B_L = B_R = 0] = 0$). In fact, $p = 1/2$ is a **sharp phase transition**:
     - For every $p \in [1/2, 1]$ and all $n > m \ge 1$, the 1-message classical **seed-chosen dictator protocol** constructs $CT'_{n,p}$ from $[CT_m \mid \leftrightarrow_Q]$ with **exact zero composable error** $\varepsilon_{\mathrm{corr}} = \varepsilon_A = \varepsilon_B = 0$.
     - For every $p \in [0, 1/2)$ and all $n > m \ge 1$, even with completely unrestricted simulators, composable extension remains impossible with an explicit $(m, n)$- and round-independent universal floor: setting $d := 2^{-(n-m)} \in (0, 1/2]$ and $t_-(d) := \frac{1 + d - \sqrt{1 - 2d}}{2} \in (0, 3/4]$ (so $1 - t_-(d) = \frac{(1 + \sqrt{1 - 2d})^2}{4} \ge \frac{1}{4}$),
       $$
       \varepsilon_{\mathrm{corr}} + \bigl(3 - (1 - p)d\bigr)\varepsilon_B + 2\varepsilon_A \;\ge\; 1 - 2p - (1 - p)^2 d,
       $$
       and for all $p \in (0, 1/2)$,
       $$
       \varepsilon_{\mathrm{corr}} + \bigl(4 + d - t_-(d)\bigr)\varepsilon_A + \Bigl(3 - t_-(d) + \frac{1}{p}\Bigr)\varepsilon_B \;\ge\; (1 - 2p)\bigl(1 - t_-(d)\bigr) \;>\; 0,
       $$
       yielding the strictly positive universal bound
       $$
       \varepsilon \;\ge\; \max\!\left(\frac{1 - 2p - (1 - p)^2 d}{6 - (1 - p)d}, \;\; \frac{(1 - 2p)\bigl(1 + \sqrt{1 - 2d}\bigr)^2}{4\bigl(7 + \sqrt{1 - 2d} + 1/p\bigr)}\right) \;>\; 0 \qquad \forall p \in [0, 1/2).
       $$

- **Corollary 1c (General Classical Common-Randomness Amplification).** Constructing an unfair common-randomness resource $[P_Y]'$ with min-entropy $H_\infty(P_Y) := -\log_2 \max_{y} P_Y(y)$ from an on-request resource $[P_X \mid \leftrightarrow_Q]$ with finite support $|\operatorname{supp}(P_X)| < 2^{H_\infty(P_Y)}$ requires
$$
\varepsilon \;\ge\; \frac{1 - |\operatorname{supp}(P_X)| \, 2^{-H_\infty(P_Y)}}{4}.
$$

- **Proposition 1 (Tightness Bracket within a Factor of 2).** For all $n > m \ge 1$, an elementary 1-message split-seed protocol achieves $\varepsilon_{\mathrm{corr}} = 0$ and $\varepsilon_A = \varepsilon_B = \frac{1 - 2^{-(n-m)}}{2}$ (and with symmetric honest abort probability $p = (4 + \Delta - \sqrt{16 + \Delta^2})/4$, $\Delta = 1 - 2^{-(n-m)}$, achieves $\varepsilon = \frac{\Delta(\sqrt{16 + \Delta^2} - \Delta)}{8} < \frac{\Delta}{2}$; at $n = m + 1$, $\varepsilon \approx 0.2207$). Thus in the on-request seed model, the optimal composable error $\varepsilon^*(m, n)$ satisfies
$$
\frac{1 - 2^{-(n-m)}}{4} \;\le\; \varepsilon^*(m, n) \;\le\; \frac{1 - 2^{-(n-m)}}{2},
$$
and the asymmetric bounds of Theorem 1 are exactly saturated ($\varepsilon_{\mathrm{corr}} = 0$, $\varepsilon_B = 0$, $\varepsilon_A = 1 - 2^{-(n-m)}$).

We further analyze the **strictly stronger synchronized / both-requested coin-toss model** $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ (discussed in Seiler and Maurer 2016, Section II.B, and used in Hofheinz, Müller-Quade, and Unruh 2006), where $CT_m^{\mathrm{sync}}$ withholds the $m$-bit string $X$ until **both** parties invoke it, thereby permitting arbitrary quantum pre-communication (such as entanglement distribution or quantum state exchange) before $X$ is generated. While Theorems 2 and 3 settle every fixed $m \ge 1$ and arbitrary one-sided pre-communication, **two-sided pre-communication with growing $m$ in this synchronous both-requested model remains open** (since Theorem 2's bound vanishes as $m \to \infty$):

- **Theorem 2 (Arbitrary Quantum Pre- and Post-Communication with Synchronized $CT_m^{\mathrm{sync}}$).** For all integers $n > m \ge 1$ and every quantum protocol with arbitrary pre-communication rounds before $CT_m^{\mathrm{sync}}$ fires and arbitrary post-communication rounds after $CT_m^{\mathrm{sync}}$ fires,
$$
\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2^m \varepsilon_A \;\ge\; 1 - 2^{-(n-m)},
\qquad
\varepsilon_{\mathrm{corr}} + \varepsilon_A + 2^m \varepsilon_B \;\ge\; 1 - 2^{-(n-m)},
$$
and hence
$$
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{2^m + 2} \;>\; 0.
$$
In particular, vanishing composable error is impossible for every fixed $m \ge 1$ and $n > m$ regardless of round count or Hilbert-space dimension, and for $m = 1$, $n \ge 2$ this already recovers the universal bound $\varepsilon \ge \frac{1 - 2^{-(n-1)}}{4} \ge \frac{1}{8}$. However, because $\frac{1 - 2^{-(n-m)}}{2^m + 2} \to 0$ as $m \to \infty$, Theorem 2 does **not** settle an $m$-independent bound for two-sided pre-communication with growing $m$.

- **Theorem 3 (One-Sided Quantum Pre-Communication with Synchronized $CT_m^{\mathrm{sync}}$ — Universal Constant).** If at most one party sends an arbitrary quantum state $M_1$ (e.g., halves of arbitrarily many EPR pairs or BB84 states) before $CT_m^{\mathrm{sync}}$ is invoked, followed by arbitrary multi-round quantum post-communication, then combining Uhlmann's theorem with quantum no-signaling operator dominance yields
$$
\varepsilon_{\mathrm{corr}} + \varepsilon_A + \varepsilon_B + \sqrt{2\varepsilon_B - \varepsilon_B^2} \;\ge\; \Delta := 1 - 2^{-(n-m)}
$$
(with $\varepsilon_A$ and $\varepsilon_B$ swapped if Bob is the pre-communication sender), and hence the universal $(m, n)$- and round-independent lower bound
$$
\varepsilon \;\ge\; \frac{1 + 3\Delta - \sqrt{1 + 6\Delta - \Delta^2}}{10} \;\ge\; \frac{5 - \sqrt{15}}{20} \;\approx\; 0.05635.
$$

---

## 2. Formal Model of Quantum Systems and Coin-Toss Resources

### 2.1. Interactive Quantum Systems and Composable Security

Following Portmann and Renner (2022, Section II) and Maurer and Renner (2011), a two-party cryptographic setting involves three classes of interactive quantum systems:

1. **Resources** $\mathcal{R}$: interactive quantum systems with two interfaces — a left interface (Alice, $A$) and a right interface (Bob, $B$). Parallel composition of two resources $\mathcal{R}_1$ and $\mathcal{R}_2$ is denoted $[\mathcal{R}_1 \mid \mathcal{R}_2]$ and exposes the corresponding interfaces of both subsystems side by side.
2. **Converters** $\alpha, \beta, \sigma, \tau$: two-interface interactive quantum systems with an inside interface (connected to a resource interface) and an outside interface. Connecting $\alpha$ to the left interface of $\mathcal{R}$ yields $\alpha \mathcal{R}$; connecting $\beta$ to the right interface yields $\mathcal{R} \beta$.
3. **Distinguishers** $\mathcal{D}$: interactive quantum systems connecting to both interfaces of a resource $\mathcal{R}$, interacting arbitrarily with $\mathcal{R}$ using unbounded quantum operations and quantum memory, and finally outputting a classical decision bit $Z \in \{0, 1\}$.

In the quantum comb instantiation (Gutoski and Watrous 2007; Chiribella, D'Ariano, and Perinotti 2009; Portmann and Renner 2022, Section II.E), each interactive quantum system with input registers $\{A_j\}_{j=1}^r$ and output registers $\{B_j\}_{j=1}^r$ is a causal completely positive trace-preserving (CPTP) map $\mathcal{E} : \mathcal{L}\bigl(\bigotimes_{j=1}^r \mathcal{H}_{A_j}\bigr) \to \mathcal{L}\bigl(\bigotimes_{j=1}^r \mathcal{H}_{B_j}\bigr)$ satisfying $\operatorname{Tr}_{B_{>k}} \circ \mathcal{E}(\rho) = \operatorname{Tr}_{B_{>k}} \circ \mathcal{E}(\rho')$ whenever $\operatorname{Tr}_{A_{>k}}(\rho) = \operatorname{Tr}_{A_{>k}}(\rho')$, realized via a sequence of CPTP maps (or Stinespring isometries) coupled by an internal quantum memory register $\mathcal{H}_R$. All proofs below depend only on this CPTP/instrument structure and trace-preserving causality, so they hold identically for finite-dimensional quantum combs of arbitrary round count $r \in \mathbb{N}$ and for separable Hilbert-space causal boxes (Portmann et al. 2017) with adaptive or unbounded round counts.

**Definition 1 (Distinguishing advantage).** For two resources $\mathcal{R}, \mathcal{S}$ with matching interfaces, the advantage of a quantum distinguisher $\mathcal{D}$ is
$$
\Delta^{\mathcal{D}}(\mathcal{R}, \mathcal{S}) \;:=\; \bigl|\Pr[\mathcal{D}(\mathcal{R}) = 1] - \Pr[\mathcal{D}(\mathcal{S}) = 1]\bigr|.
$$
The information-theoretic distinguishing distance is $d(\mathcal{R}, \mathcal{S}) := \sup_{\mathcal{D}} \Delta^{\mathcal{D}}(\mathcal{R}, \mathcal{S})$, where the supremum ranges over all unbounded interactive quantum distinguishers. We write $\mathcal{R} \approx_\varepsilon \mathcal{S}$ iff $d(\mathcal{R}, \mathcal{S}) \le \varepsilon$.

### 2.2. Available and Target Coin-Toss Resources

Let $n > m \ge 1$ be integers.

**Definition 2 (Bidirectional quantum channel $\leftrightarrow_Q$).** The resource $\leftrightarrow_Q$ faithfully and coherently forwards every quantum register submitted at its left interface to its right interface, and vice versa (applying the identity quantum channel $\operatorname{id}$ on every transmitted register).

**Definition 3 (On-request ideal $m$-bit coin-toss resource $CT_m$ and unfair variant $CT'_m$).**
- **$CT_m$** (Seiler and Maurer 2016, Definition 3): Upon initialization, $CT_m$ samples a classical string $X \sim \operatorname{Unif}(\{0, 1\}^m)$ once and stores it in an immutable internal classical register. Whenever either party queries its $CT_m$ port (`get_seed`), **$CT_m$ immediately outputs $|X\rangle\langle X|$ on request, without waiting for the other party or any quantum communication**. Equivalently, $CT_m$ is the exact convex mixture
$$
CT_m \;=\; \frac{1}{2^m} \sum_{x \in \{0, 1\}^m} CT_m^{(x)},
$$
where $CT_m^{(x)}$ is the deterministic classical resource that answers every query on both interfaces with the fixed string $x$. (This convex decomposition continues to hold even if a quantum converter queries $CT_m$ coherently in a superposition of querying and not querying, or queries $CT_m$ multiple times.)
- **$CT'_m$** (unfair/aborting variant): Like $CT_m$, except a dishonest interface may set a flag to learn $X$ first and arbitrarily delay or withhold delivery to the honest party; a filter $\phi_m$ blocks the flag so that $\phi_m CT'_m \phi_m = CT_m$.

**Definition 4 (Ideal target $n$-bit coin-toss resource $CT'_n$ with adversarial delivery/abort control).**
Upon initialization, $CT'_n$ samples a classical string $Y_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ once and stores it in an immutable (read-only) classical register.
- **Honest behavior ($\phi CT'_n \phi = CT_n$):** When the filter $\phi$ is attached to both interfaces, upon receiving `get` at Alice's and Bob's interfaces, $CT_n$ outputs the same string $Y_{\mathrm{box}} \in \{0, 1\}^n$ at both interfaces.
- **Adversarial delivery/abort control ($\phi CT'_n$ or $CT'_n \phi$):** At an unfiltered (dishonest) interface, the dishonest party may set a flag (as in Seiler and Maurer 2016, Definition 3, and the standard UC coin-toss functionality with abort $\mathcal{F}_{\mathrm{coin}}^n$) so that when the honest party requests its output (`get`), $Y_{\mathrm{box}}$ is delivered to the dishonest party first. The dishonest party may then choose either to allow delivery of the **unaltered** string $Y_{\mathrm{box}}$ to the honest party at any later point, or to withhold/abort delivery (in which case the honest party receives $\bot$ or no output). Crucially, the dishonest party can never alter the classical register $Y_{\mathrm{box}}$: the honest party's output always belongs to $\{Y_{\mathrm{box}}, \bot\}$.

**Definition 5 (Composable quantum coin-toss extension).** A quantum protocol $\pi = (\alpha, \beta)$ constructs $CT'_n$ from $[CT_m \mid \leftrightarrow_Q]$ with errors $(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$ (and overall security parameter $\varepsilon = \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$) if there exist quantum simulators (converters) $\sigma, \tau$ such that
$$
\begin{aligned}
\alpha [CT_m \mid \leftrightarrow_Q] \beta &\;\approx_{\varepsilon_{\mathrm{corr}}}\; \phi CT'_n \phi = CT_n, && \text{(correctness)} \\
\alpha [CT_m \mid \leftrightarrow_Q] &\;\approx_{\varepsilon_B}\; \phi CT'_n \sigma, && \text{(security against dishonest Bob)} \\
[CT_m \mid \leftrightarrow_Q] \beta &\;\approx_{\varepsilon_A}\; \tau CT'_n \phi. && \text{(security against dishonest Alice)}
\end{aligned}
$$

---

## 3. Proof of Theorem 1 and Corollaries

Why is a classical proof such as Seiler and Maurer (2016) not immediately applicable to quantum protocols? Seiler and Maurer model all systems as classical *random systems* governed by conditional probability distributions over classical message histories, and their proof constructs a distinguisher $D''$ that "samples $\phi CT'_n \sigma$ from the instances that output $x'$." In the quantum setting, protocol messages are entangled quantum states that cannot be cloned, recorded in a classical transcript, or conditioned on mid-interaction.

The key observation that lifts the impossibility completely to arbitrary quantum interactive systems is that, in $[CT_m \mid \leftrightarrow_Q]$, the seed query `get_seed` occurs **prior to any quantum channel input from the adversary**, and its response $X \in \{0, 1\}^m \cup \{\bot\}$ is **classical**. Consequently:
1. Buffering any initial quantum message $M_0$ (resp. $N_0$) emitted before channel input keeps all quantum coherence intact, and initial preparations on the left and right act on disjoint tensor factors and commute.
2. Conditioning the fixed quantum interactive system $\phi CT'_n \sigma$ on the classical outcome $X = x$ of its initial seed response produces a well-defined normalized density operator $\rho^{(x)}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}$ together with a CPTP post-seed continuation comb $\mathcal{M}_{\mathrm{rem}}^{(x)}$, which an information-theoretically unbounded quantum distinguisher $D''$ can prepare directly as a single local CPTP state-preparation map without cloning or rewinding the target system $T$.
3. Because $Y_{\mathrm{box}}$ and $Y'_{\mathrm{box}}$ are immutable classical registers inside the two ideal $CT'_n$ resources, arbitrary subsequent coherent quantum interaction between $\mathcal{M}_{\mathrm{rem}}^{(x')}$ and $\tau$ preserves the joint classical marginal distribution of $(Y_{\mathrm{box}}, Y'_{\mathrm{box}}, X')$.

We now give the complete, step-by-step proof.

### Proof of Theorem 1

Fix integers $n > m \ge 1$, a quantum protocol $\pi = (\alpha, \beta)$, and quantum simulators $\sigma, \tau$ satisfying Definition 5 with errors $(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$. We construct four explicit quantum distinguishers $D$, $D'$, $D_{\mathrm{seed}}$, and $D''$.

#### Step 1: Correctness distinguisher $D$

Let $D$ be the distinguisher connecting to two-interface $n$-bit coin-toss systems that sends `get` at both interfaces, receives $Y, Y' \in \{0, 1\}^n \cup \{\bot\}$, and outputs $Z = 1$ if and only if $Y = Y' \in \{0, 1\}^n$ (in particular, neither side outputs $\bot$). By Definition 4, $\Pr[D(CT_n) = 1] = 1$. By the correctness condition $\alpha [CT_m \mid \leftrightarrow_Q] \beta \approx_{\varepsilon_{\mathrm{corr}}} CT_n$,
$$
\Pr\bigl[D(\alpha [CT_m \mid \leftrightarrow_Q] \beta) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}}.
\tag{1}
$$

#### Step 2: Quantum seed-forwarding distinguisher $D'$ and classical conditioning of $\phi CT'_n \sigma$

Let $D'$ be the interactive quantum distinguisher connecting to an unknown system $S \in \bigl\{\alpha [CT_m \mid \leftrightarrow_Q], \, \phi CT'_n \sigma\bigr\}$, whose left interface is Alice's outer interface and whose right interface consists of Bob's seed port $B_{\mathrm{ct}}$ and Bob's quantum channel port $B_{\mathrm{ch}}$:

1. **Initial seed query (no input on $B_{\mathrm{ch}}$):** $D'$ sends `get` to $S$'s left outer interface and sends `get_seed` to $S$'s right seed port $B_{\mathrm{ct}}$, without sending any quantum message into $B_{\mathrm{ch}}$. If $S$ emits any initial quantum message $M_0$ on $B_{\mathrm{ch}}$ before receiving input from Bob, $D'$ holds $M_0$ coherently in an internal quantum memory buffer without measuring it.
2. **Classical seed readout:** Let $X \in \{0, 1\}^m \cup \{\bot\}$ denote the classical response returned by $S$ on $B_{\mathrm{ct}}$ (where $X = \bot$ captures the event that $S$ fails to output a valid $m$-bit string prior to receiving channel input on $B_{\mathrm{ch}}$). If $X = \bot$, $D'$ outputs $Z = 0$ and halts.
3. **Coherent emulation of Bob:** If $X = x \in \{0, 1\}^m$, $D'$ internally instantiates the quantum system $[CT_m^{(x)} \mid \leftrightarrow_Q] \beta$ (honest Bob with his seed port hardwired to the constant classical string $x$), activates Bob's outer interface with `get`, delivers the buffered register $M_0$ (if any) to $\beta$, forwards any initial quantum message $N_0$ emitted by $\beta$ to $S$'s $B_{\mathrm{ch}}$ port, and coherently forwards all subsequent quantum messages via the identity channel between $S$'s $B_{\mathrm{ch}}$ port and $\beta$'s $\leftrightarrow_Q$ port.
4. **Decision:** Upon completion, $D'$ reads the classical output $Y \in \{0, 1\}^n \cup \{\bot\}$ from $S$'s left outer interface and $Y' \in \{0, 1\}^n \cup \{\bot\}$ from its internal $\beta$'s outer interface, and outputs $Z = 1$ iff $Y = Y' \in \{0, 1\}^n$.

**Behavior of $D'$ on the real system $S = \alpha [CT_m \mid \leftrightarrow_Q]$.** Because $CT_m = 2^{-m} \sum_{x \in \{0,1\}^m} CT_m^{(x)}$ answers `get_seed` immediately with $X \sim \operatorname{Unif}(\{0, 1\}^m)$ (so $X \neq \bot$ with probability $1$), conditioned on $X = x$, the left system is $\alpha [CT_m^{(x)} \mid \leftrightarrow_Q]$ and the internal right system is $[CT_m^{(x)} \mid \leftrightarrow_Q] \beta$. Whether $\alpha$ sends an initial quantum message $M_0$ first, $\beta$ sends $N_0$ first, or both emit initial messages concurrently, their pre-interaction local preparations act on disjoint tensor factors and commute; hence the joint quantum state after exchanging $(M_0, N_0)$ and all subsequent rounds is identical to $\alpha [CT_m^{(x)} \mid \leftrightarrow_Q] \beta$. Averaging over $x \sim \operatorname{Unif}(\{0, 1\}^m)$ yields the exact identity
$$
\Pr\bigl[D'(\alpha [CT_m \mid \leftrightarrow_Q]) = 1\bigr] \;=\; \Pr\bigl[D(\alpha [CT_m \mid \leftrightarrow_Q] \beta) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}}.
\tag{2}
$$
By security against dishonest Bob ($\alpha [CT_m \mid \leftrightarrow_Q] \approx_{\varepsilon_B} \phi CT'_n \sigma$),
$$
\Pr\bigl[D'(\phi CT'_n \sigma) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B.
\tag{3}
$$

**Decomposition of $\phi CT'_n \sigma$ right after Step 2.** Consider the fixed system $\phi CT'_n \sigma$ after receiving only the fixed classical inputs (`get` on the left, `get_seed` on $B_{\mathrm{ct}}$, and zero input on $B_{\mathrm{ch}}$). Because $\phi CT'_n \sigma$ is a causal CPTP quantum system and $X \in \{0, 1\}^m \cup \{\bot\}$ is classical, its output at the end of Step 2 is a classical-quantum state
$$
\rho_{\mathrm{init}} \;=\; \sum_{x \in \{0,1\}^m \cup \{\bot\}} p_X(x) \, |x\rangle\langle x|_X \otimes \rho^{(x)}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma},
\tag{4}
$$
where:
- $p_X(x) := \Pr^{\phi CT'_n \sigma}[X = x]$ with $\sum_{x \in \{0,1\}^m} p_X(x) + p_X(\bot) = 1$;
- $Y_{\mathrm{box}} \in \{0, 1\}^n$ is the immutable classical register inside the left ideal resource $CT'_n$;
- $F_{\mathrm{out}} \in \{\text{held}, \text{delivered}, \text{aborted}\}$ records whether $CT'_n$ has already delivered $Y_{\mathrm{box}}$ (or $\bot$) to Alice's outer interface;
- $M_0$ is any buffered initial quantum message emitted on $B_{\mathrm{ch}}$;
- $R_\sigma$ is $\sigma$'s internal quantum memory register.

Notice that this decomposition holds whether $\sigma$ has already queried $CT'_n$ before outputting $X$ or queries $CT'_n$ only later during Phase 2: since $Y_{\mathrm{box}}$ is sampled once inside $CT'_n$ and is classical and read-only, for every $x \in \mathcal{S}_+ := \{x \in \{0, 1\}^m : p_X(x) > 0\}$, the normalized density operator $\rho^{(x)}$ has the block-diagonal classical-quantum form
$$
\rho^{(x)}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}
\;=\;
\sum_{y \in \{0, 1\}^n} r(y \mid x) \, |y\rangle\langle y|_{Y_{\mathrm{box}}} \otimes \rho^{(x, y)}_{F_{\mathrm{out}}, M_0, R_\sigma},
\qquad
r(y \mid x) \ge 0, \quad \sum_{y \in \{0,1\}^n} r(y \mid x) = 1,
\tag{5}
$$
where each $\rho^{(x, y)}$ is a normalized density operator (whenever $r(y \mid x) > 0$). Moreover, conditioned on $X = x \in \mathcal{S}_+$, the subsequent interactive behavior of $\phi CT'_n \sigma$ is a valid CPTP quantum comb (resp. causal box) $\mathcal{M}_{\mathrm{rem}}^{(x)}$ acting on $(F_{\mathrm{out}}, R_\sigma)$ and future quantum messages on $B_{\mathrm{ch}}$, classically controlled on the unaltered register $Y_{\mathrm{box}}$ (and outputting only $Y \in \{Y_{\mathrm{box}}, \bot\}$ at Alice's outer interface).

For each $x \in \mathcal{S}_+$, let $\mathcal{L}^{(x)}$ denote the well-defined interactive quantum system that initializes in $\rho^{(x)}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}$, emits $M_0$ on $B_{\mathrm{ch}}$, and executes $\mathcal{M}_{\mathrm{rem}}^{(x)}$. Define the scalar function $q : \{0, 1\}^m \to [0, 1]$ by
$$
q(x) \;:=\;
\begin{cases}
\Pr\bigl[\mathcal{L}^{(x)} \text{ interacting coherently with } [CT_m^{(x)} \mid \leftrightarrow_Q]\beta \text{ outputs } Y = Y' \in \{0,1\}^n\bigr], & x \in \mathcal{S}_+, \\
0, & x \in \{0, 1\}^m \setminus \mathcal{S}_+.
\end{cases}
\tag{6}
$$
By linearity of quantum evolution over the classical branches $X = x$ in (4) (and the fact that $D'$ outputs $0$ on $X = \bot$), Equation (3) becomes
$$
\sum_{x \in \{0, 1\}^m} p_X(x) \, q(x) \;=\; \Pr\bigl[D'(\phi CT'_n \sigma) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B.
\tag{7}
$$

#### Step 3: Reweighting $p_X$ to uniform via the seed-only distinguisher $D_{\mathrm{seed}}$

Let $D_{\mathrm{seed}}$ be the distinguisher connecting to $S \in \bigl\{\alpha [CT_m \mid \leftrightarrow_Q], \, \phi CT'_n \sigma\bigr\}$ that sends `get` at $S$'s left interface and `get_seed` at $S$'s right port $B_{\mathrm{ct}}$ (sending nothing on $B_{\mathrm{ch}}$ and discarding any emitted $M_0$). Upon receiving $X \in \{0, 1\}^m \cup \{\bot\}$ from $B_{\mathrm{ct}}$, if $X = x \in \{0, 1\}^m$ then $D_{\mathrm{seed}}$ outputs $1$ with probability $q(x)$ (a fixed classical coin flip parameterized by the known constants $q(x) \in [0, 1]$) and $0$ otherwise; if $X = \bot$, $D_{\mathrm{seed}}$ outputs $0$.

Then:
- $\Pr\bigl[D_{\mathrm{seed}}(\phi CT'_n \sigma) = 1\bigr] = \sum_{x \in \{0,1\}^m} p_X(x) \, q(x) \ge 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B$, by (7);
- $\Pr\bigl[D_{\mathrm{seed}}(\alpha [CT_m \mid \leftrightarrow_Q]) = 1\bigr] = \frac{1}{2^m} \sum_{x \in \{0,1\}^m} q(x)$, since $CT_m$ returns uniform $X \in \{0, 1\}^m$ (never $\bot$).

Applying security against dishonest Bob ($\alpha [CT_m \mid \leftrightarrow_Q] \approx_{\varepsilon_B} \phi CT'_n \sigma$) to $D_{\mathrm{seed}}$ gives
$$
\frac{1}{2^m} \sum_{x \in \{0, 1\}^m} q(x) \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B.
\tag{8}
$$
Notice that any nonzero failure/stalling probability $p_X(\bot) > 0$ of $\sigma$ is absorbed seamlessly into (7)–(8) with zero extra penalty.

#### Step 4: Quantum state-conditioned distinguisher $D''$ against dishonest Alice

Now let $D''$ be the interactive quantum distinguisher connecting to an unknown system $T \in \bigl\{[CT_m \mid \leftrightarrow_Q]\beta, \, \tau CT'_n \phi\bigr\}$, whose left interface consists of Alice's seed port $A_{\mathrm{ct}}$ and channel port $A_{\mathrm{ch}}$, and whose right interface is Bob's outer interface:

1. **Initial seed query (no input on $A_{\mathrm{ch}}$):** $D''$ sends `get` to $T$'s right outer interface and sends `get_seed` to $T$'s left seed port $A_{\mathrm{ct}}$, buffering coherently in quantum memory any initial quantum message $N_0$ emitted by $T$ on $A_{\mathrm{ch}}$ without sending anything into $A_{\mathrm{ch}}$ yet.
2. **Classical seed readout:** Let $X' \in \{0, 1\}^m \cup \{\bot\}$ be the classical response on $A_{\mathrm{ct}}$. If $X' = \bot$ or $X' \notin \mathcal{S}_+$ (i.e. $p_X(X') = 0$), $D''$ outputs $Z = 0$ and halts.
3. **Local preparation of $\mathcal{L}^{(x')}$ and coherent quantum interaction:** If $X' = x' \in \mathcal{S}_+$, $D''$ locally prepares the fixed normalized density operator $\rho^{(x')}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}$ in its own quantum memory (a valid local CPTP state-preparation map, since $\rho^{(x')}$ depends solely on the fixed system $\phi CT'_n \sigma$ and the classical string $x'$, and requires neither cloning nor rewinding $T$). $D''$ then instantiates $\mathcal{L}^{(x')}$: it delivers $M_0$ to $T$'s $A_{\mathrm{ch}}$ port, feeds the buffered register $N_0$ to $\mathcal{M}_{\mathrm{rem}}^{(x')}$, and coherently forwards all subsequent quantum messages via the identity channel between $\mathcal{M}_{\mathrm{rem}}^{(x')}$ and $T$'s $A_{\mathrm{ch}}$ port.
4. **Decision:** Upon completion, $D''$ reads the classical output $Y \in \{0, 1\}^n \cup \{\bot\}$ from $\mathcal{L}^{(x')}$'s left outer interface and $Y' \in \{0, 1\}^n \cup \{\bot\}$ from $T$'s right outer interface, and outputs $Z = 1$ iff $Y = Y' \in \{0, 1\}^n$.

**Behavior of $D''$ on the real system $T = [CT_m \mid \leftrightarrow_Q]\beta$.** Here $A_{\mathrm{ct}}$ immediately outputs $X' \sim \operatorname{Unif}(\{0, 1\}^m)$ (never $\bot$). Conditioned on $X' = x' \in \mathcal{S}_+$, $T$ is $[CT_m^{(x')} \mid \leftrightarrow_Q]\beta$, whose pre-interaction preparation (emitting $N_0$) acts on a tensor factor disjoint from $D''$'s local preparation of $\rho^{(x')}$ (emitting $M_0$). Because local preparations on disjoint tensor factors commute, the joint state right before $(M_0, N_0)$ are exchanged is the exact tensor product $\rho^{(x')} \otimes \sigma_\beta^{(x')}$ — identical to the state in $\mathcal{L}^{(x')}$ interacting with $[CT_m^{(x')} \mid \leftrightarrow_Q]\beta$. Hence $D''$ outputs $1$ with probability $q(x')$ for $x' \in \mathcal{S}_+$, and with probability $0 = q(x')$ for $x' \notin \mathcal{S}_+$. Averaging over $X' \sim \operatorname{Unif}(\{0, 1\}^m)$ and using (8) yields
$$
\Pr\bigl[D''([CT_m \mid \leftrightarrow_Q]\beta) = 1\bigr] \;=\; \frac{1}{2^m} \sum_{x' \in \{0, 1\}^m} q(x') \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B.
\tag{9}
$$
By security against dishonest Alice ($[CT_m \mid \leftrightarrow_Q]\beta \approx_{\varepsilon_A} \tau CT'_n \phi$),
$$
\Pr\bigl[D''(\tau CT'_n \phi) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B - \varepsilon_A.
\tag{10}
$$

#### Step 5: Information-theoretic upper bound on $\Pr[D''(\tau CT'_n \phi) = 1]$

Analyze the execution of $D''(\tau CT'_n \phi)$:
1. Inside the right ideal resource $CT'_n \phi$, the immutable classical register $Y'_{\mathrm{box}}$ is sampled uniformly from $\{0, 1\}^n$.
2. During Steps 1–2, $\tau$ (which may inspect $Y'_{\mathrm{box}}$ if it set the early-learning flag) outputs a classical string $X' \in \{0, 1\}^m \cup \{\bot\}$ according to some conditional probability distribution $\Pr[X' = x' \mid Y'_{\mathrm{box}} = y']$, along with some internal state on $(N_0, R_\tau)$.
3. In Step 3, conditioned on $X' = x' \in \mathcal{S}_+$, $D''$ locally prepares $\rho^{(x')}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}$ **independently** of $(Y'_{\mathrm{box}}, N_0, R_\tau)$. Hence, immediately after Step 3, the joint probability of $(Y'_{\mathrm{box}} = y', \, X' = x', \, Y_{\mathrm{box}} = y)$ is
$$
\Pr\bigl[Y'_{\mathrm{box}} = y', \; X' = x', \; Y_{\mathrm{box}} = y\bigr]
\;=\; \frac{1}{2^n} \, \Pr\bigl[X' = x' \mid Y'_{\mathrm{box}} = y'\bigr] \, r(y \mid x').
$$
4. During the subsequent coherent quantum interaction between $\mathcal{M}_{\mathrm{rem}}^{(x')}$ and $\tau$, every quantum operation acts on $(F_{\mathrm{out}}, M_0, R_\sigma, N_0, R_\tau)$ controlled classically on the **immutable** classical registers $(Y_{\mathrm{box}}, Y'_{\mathrm{box}})$. In particular, no CPTP map in this interaction alters the classical values stored in $Y_{\mathrm{box}}$ or $Y'_{\mathrm{box}}$, and by Definition 4 the final outputs satisfy $Y \in \{Y_{\mathrm{box}}, \bot\}$ and $Y' \in \{Y'_{\mathrm{box}}, \bot\}$.
5. Consequently, the acceptance event $\{Z = 1\} = \{Y = Y' \in \{0, 1\}^n\}$ is contained in the event $\{X' \in \mathcal{S}_+ \text{ and } Y_{\mathrm{box}} = Y'_{\mathrm{box}}\}$. Using $\Pr[X' = x' \mid Y'_{\mathrm{box}} = y'] \le 1$ and $\sum_{y' \in \{0,1\}^n} r(y' \mid x') = 1$ from (5),
$$
\begin{aligned}
\Pr\bigl[D''(\tau CT'_n \phi) = 1\bigr]
&\;\le\; \Pr\bigl[X' \in \mathcal{S}_+ \text{ and } Y_{\mathrm{box}} = Y'_{\mathrm{box}}\bigr] \\
&\;=\; \sum_{y' \in \{0,1\}^n} \sum_{x' \in \mathcal{S}_+} \frac{1}{2^n} \, \Pr\bigl[X' = x' \mid Y'_{\mathrm{box}} = y'\bigr] \, r(y' \mid x') \\
&\;\le\; \frac{1}{2^n} \sum_{x' \in \mathcal{S}_+} \sum_{y' \in \{0,1\}^n} r(y' \mid x') \\
&\;=\; \frac{|\mathcal{S}_+|}{2^n} \;\le\; \frac{2^m}{2^n} \;=\; 2^{-(n-m)}.
\end{aligned}
\tag{11}
$$

Combining (10) and (11) yields
$$
1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B - \varepsilon_A \;\le\; 2^{-(n-m)}
\quad\Longleftrightarrow\quad
\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \;\ge\; 1 - 2^{-(n-m)}.
$$
By exact left-right symmetry between Alice and Bob (interchanging the roles of $(\alpha, \sigma)$ and $(\beta, \tau)$), we simultaneously obtain
$$
\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2\varepsilon_A \;\ge\; 1 - 2^{-(n-m)}.
$$
Setting $\varepsilon = \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$ and noting $n - m \ge 1$ gives
$$
4\varepsilon \;\ge\; 1 - 2^{-(n-m)} \;\ge\; \frac{1}{2}
\quad\Longrightarrow\quad
\varepsilon \;\ge\; \frac{1 - 2^{-(n-m)}}{4} \;\ge\; \frac{1}{8}. \qquad \square
$$

### Proofs of Corollaries 1a, 1b, 1c and Proposition 1

- **Proof of Corollary 1a (Unfair $CT'_m$).** Suppose $(\alpha, \beta)$ constructs $CT'_n$ from $[CT'_m \mid \leftrightarrow_Q]$ with simulators $\sigma', \tau'$, meaning $\alpha [\phi_m CT'_m \phi_m \mid \leftrightarrow_Q] \beta \approx_{\varepsilon_{\mathrm{corr}}} CT_n$, $\alpha [\phi_m CT'_m \mid \leftrightarrow_Q] \approx_{\varepsilon_B} \phi CT'_n \sigma'$, and $[CT'_m \phi_m \mid \leftrightarrow_Q] \beta \approx_{\varepsilon_A} \tau' CT'_n \phi$. Attaching the filter $\phi_m$ to the free $CT'_m$ port on both sides of the second and third relations (using contractivity of $d(\cdot,\cdot)$ under composition and $\phi_m CT'_m \phi_m = CT_m$) yields $\alpha [CT_m \mid \leftrightarrow_Q] \approx_{\varepsilon_B} \phi CT'_n (\sigma' \phi_{m,\mathrm{ct}})$ and $[CT_m \mid \leftrightarrow_Q] \beta \approx_{\varepsilon_A} (\phi_{m,\mathrm{ct}} \tau') CT'_n \phi$. Theorem 1 then applies verbatim. $\square$

- **Proof of Corollary 1b ($p$-biased unfair target $CT'_{n,p}$).** Let $CT'_{n,p}$ sample $Y_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ together with an independent classical bias coin $B \sim \operatorname{Bernoulli}(p)$: when $B = 0$ the dishonest party has only delivery/delay/abort control (so the honest interface outputs $Y \in \{Y_{\mathrm{box}}, \bot\}$ with $Y_{\mathrm{box}}$ immutable), whereas when $B = 1$ the dishonest party may overwrite the honest party's output with any string $Y^* \in \{0, 1\}^n \cup \{\bot\}$ of its choice. In the unrestricted definition of $CT'_{n,p}$, the dishonest party may inspect $(Y_{\mathrm{box}}, B)$ upon request (including prior to answering `get_seed`).

  Steps 1–4 of Theorem 1 remain identical, yielding $\Pr[D''(\tau CT'_{n,p} \phi) = 1] \ge 1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B - \varepsilon_A$. Right after Step 2 of $D'$ on $\phi CT'_{n,p} \sigma$, the state $\rho^{(x)}$ conditioned on $X = x \in \mathcal{S}_+$ is block-diagonal in the immutable classical pair $(Y_{\mathrm{box}}, B_L) \in \{0, 1\}^n \times \{0, 1\}$, with joint probabilities
  $$
  r(y, b_L \mid x) \;:=\; \Pr^{\phi CT'_{n,p}\sigma}[Y_{\mathrm{box}} = y, \; B_L = b_L \mid X = x],
  \qquad
  a(x) \;:=\; \sum_{y \in \{0,1\}^n} r(y, 0 \mid x) \;=\; \Pr^{\phi CT'_{n,p}\sigma}[B_L = 0 \mid X = x] \in [0, 1].
  $$
  Notice why naive independence of $B_L$ and $B_R$ fails in general: in $D''(\tau CT'_{n,p}\phi)$, the left state $\rho^{(x')}$ (and hence $B_L$) is sampled conditioned on $X' = x'$, which $\tau$ may correlate with $B_R$. For instance, at $p = 1/2$ and $m = 1$, unrestricted simulators setting $X = B_L$ and $X' = 1 - B_R$ induce $B_L = 1 - B_R$ on every run, so $\Pr[B_L = 0 \text{ and } B_R = 0] = 0$ and one of the two simulators always holds overwrite power, allowing $\Pr[D''(\tau CT'_{n,1/2}\phi) = 1] = 1$.

  Let $p_{X'}(x) := \Pr^{\tau CT'_{n,p}\phi}[X' = x]$, $q_R(x, y') := \Pr^{\tau CT'_{n,p}\phi}[X' = x, Y'_{\mathrm{box}} = y', B_R = 0] = \frac{1-p}{2^n}\Pr[X' = x \mid Y'_{\mathrm{box}} = y', B_R = 0]$, and $u(x) := \sum_{y' \in \{0,1\}^n} q_R(x, y') = \Pr^{\tau CT'_{n,p}\phi}[X' = x, B_R = 0] \le p_{X'}(x)$. Define $b(x) := u(x) / p_{X'}(x) = \Pr^{\tau CT'_{n,p}\phi}[B_R = 0 \mid X' = x] \in [0, 1]$ when $p_{X'}(x) > 0$, and $b(x) := 1$ when $p_{X'}(x) = 0$. In $D''(\tau CT'_{n,p}\phi)$, conditioned on $X' = x \in \mathcal{S}_+$, $D''$ prepares $\rho^{(x)}$ independently of $(Y'_{\mathrm{box}}, B_R, N_0, R_\tau)$. Partitioning $\{Z = 1, X' = x\}$ into the three disjoint events $\{B_R = 1\}$, $\{B_R = 0, B_L = 1\}$, and $\{B_R = 0, B_L = 0\}$ — and noting that on $\{B_R = 0, B_L = 0\}$ neither party can overwrite, so $\{Z = 1, B_R = 0, B_L = 0\} \subseteq \{Y_{\mathrm{box}} = Y'_{\mathrm{box}}, B_R = 0, B_L = 0\}$ — yields the exact upper bound for every $x \in \mathcal{S}_+$:
  $$
  \Pr[Z = 1, \; X' = x]
  \;\le\; \bigl(p_{X'}(x) - u(x)\bigr) + u(x)\bigl(1 - a(x)\bigr) + \sum_{y' \in \{0,1\}^n} q_R(x, y') \, r(y', 0 \mid x).
  \tag{11a}
  $$
  We now prove Parts I and II directly from (11a).

  - **Proof of Part I (Coin-oblivious seed simulators, all $p \in [0, 1)$).** Suppose $\sigma$ does not learn $B_L$ (nor receive any signal dependent on $B_L$) before answering `get_seed`. Then $X$ is independent of $B_L$ in $\rho_{\mathrm{init}}$, so $a(x) = 1 - p$ for every $x \in \mathcal{S}_+$, and $r(y, 0 \mid x) = (1 - p)\, r_0(y \mid x)$ where $r_0(y \mid x) := \Pr^{\phi CT'_{n,p}\sigma}[Y_{\mathrm{box}} = y \mid X = x, B_L = 0]$ satisfies $\sum_{y \in \{0,1\}^n} r_0(y \mid x) = 1$. Even with $\tau$ completely unrestricted, substituting $a(x) = 1 - p$ and $q_R(x, y') \le \frac{1-p}{2^n}$ into (11a) and summing over $x \in \mathcal{S}_+$ gives
    $$
    \begin{aligned}
    \Pr\bigl[D''(\tau CT'_{n,p} \phi) = 1\bigr]
    &\;\le\; \sum_{x \in \mathcal{S}_+} \bigl(p_{X'}(x) - u(x)\bigr)
      + p \sum_{x \in \mathcal{S}_+} u(x)
      + \frac{(1 - p)^2}{2^n} \sum_{x \in \mathcal{S}_+} \sum_{y' \in \{0,1\}^n} r_0(y' \mid x) \\
    &\;\le\; \Pr[B_R = 1] + p\,\Pr[B_R = 0] + (1 - p)^2 \frac{|\mathcal{S}_+|}{2^n} \\
    &\;\le\; p + p(1 - p) + (1 - p)^2 2^{-(n-m)}
      \;=\; 1 - (1 - p)^2 \bigl(1 - 2^{-(n-m)}\bigr).
    \end{aligned}
    $$
    Combining with (10) yields $\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \ge (1 - p)^2(1 - 2^{-(n-m)})$. By Alice–Bob symmetry, if $\tau$ is coin-oblivious prior to seed release ($X' \perp B_R$), then $\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2\varepsilon_A \ge (1 - p)^2(1 - 2^{-(n-m)})$. Hence $\varepsilon \ge \frac{(1 - p)^2(1 - 2^{-(n-m)})}{4} \ge \frac{(1 - p)^2}{8}$ whenever at least one simulator is coin-oblivious prior to seed release.

  - **Proof of Part II (Unrestricted simulators — exact threshold at $p = 1/2$).**
    1. *Exact zero-error construction for all $p \in [1/2, 1]$ and $n > m \ge 1$:* Consider the 1-message classical **seed-chosen dictator protocol** $(\alpha_{\mathrm{dict}}, \beta_{\mathrm{dict}})$: upon `get`, Alice and Bob each query $X \in \{0, 1\}^m$ from $CT_m$. If the first bit $X_1 = 0$, Alice samples $Y \sim \operatorname{Unif}(\{0, 1\}^n)$, sends $|Y\rangle$ to Bob, and outputs $Y$ (Bob measures the incoming message in the computational basis and outputs the outcome, or $\bot$ if none arrives). If $X_1 = 1$, Bob samples $Y \sim \operatorname{Unif}(\{0, 1\}^n)$, sends $|Y\rangle$ to Alice, and outputs $Y$ (Alice measures and outputs the outcome, or $\bot$). Clearly $\varepsilon_{\mathrm{corr}} = 0$. Against dishonest Bob, define $\sigma_{\mathrm{dict}}$ as follows: read $(B_L, Y_{\mathrm{box}})$ from $CT'_{n,p}$; sample an independent coin $C \sim \operatorname{Bernoulli}(\frac{1}{2p})$ and define $X_1 := B_L \cdot C \in \{0, 1\}$ (so $\Pr[X_1 = 1] = p \cdot \frac{1}{2p} = \frac{1}{2}$ and $X_1 = 1 \implies B_L = 1$) together with independent uniform $X_{2..m} \sim \operatorname{Unif}(\{0, 1\}^{m-1})$; answer Bob's `get_seed` with $X = (X_1, X_{2..m})$. Once Alice activates `get`: if $X_1 = 0$, send $|Y_{\mathrm{box}}\rangle$ on $\leftrightarrow_Q$ and deliver $Y_{\mathrm{box}}$ to Alice (independent of $X$, identically distributed to the real world); if $X_1 = 1$ (which guarantees $B_L = 1$), measure Bob's incoming message in the computational basis to get $Y^* \in \{0, 1\}^n \cup \{\bot\}$ and use the $B_L = 1$ overwrite privilege to set Alice's output to $Y^*$. For every interactive quantum distinguisher and every message scheduling, the real and ideal systems are identically distributed, so $\varepsilon_B = 0$. By symmetry, $\tau_{\mathrm{dict}}$ (with $X'_1 = 1 - B_R \cdot C'$) achieves $\varepsilon_A = 0$. (At $p = 1/2$ and $m = 1$, $C = C' = 1$ deterministically, giving precisely $X = B_L$ and $X' = 1 - B_R$.)
    2. *Unconditional impossibility for all $p \in [0, 1/2)$ and $n > m \ge 1$:* Set $d := 2^{-(n-m)} \in (0, 1/2]$ and $\delta := \frac{1 - p}{2^n} = (1 - p) d \, 2^{-m}$. We derive two complementary bounds directly from (11a):
       - **Bound A (No-split bound):** Since $r(y', 0 \mid x) \le \sum_y r(y, 0 \mid x) = a(x)$ and $q_R(x, y') \le \delta$, we have $\sum_{y'} q_R(x, y') r(y', 0 \mid x) \le \min(u(x) a(x), \delta a(x)) = a(x) \min(u(x), \delta)$, so (11a) gives
         $$
         \Pr[Z = 1, \; X' = x] \;\le\; p_{X'}(x) - a(x)\bigl(u(x) - \delta\bigr)_+.
         $$
         We claim the pointwise inequality $P - a(u - \delta)_+ \le (P - u) + P(1 - a) + \delta a$ holds for all $P \ge u \ge 0$, $a \in [0, 1]$, $\delta \ge 0$: if $u \le \delta$, then $(1 - a)P + a\delta \ge (1 - a)u + au = u \iff P \le (P - u) + P(1 - a) + \delta a$; if $u > \delta$, then the RHS minus the LHS equals $(1 - a)(P - u) \ge 0$. Applying this to $P = p_{X'}(x)$, $u = u(x)$, $a = a(x)$ and summing over $x \in \mathcal{S}_+$ gives
         $$
         \Pr\bigl[D''(\tau CT'_{n,p}\phi) = 1\bigr]
         \;\le\; \sum_{x \in \mathcal{S}_+} \bigl(p_{X'}(x) - u(x)\bigr)
           + \sum_{x \in \mathcal{S}_+} p_{X'}(x)\bigl(1 - a(x)\bigr)
           + \delta \sum_{x \in \mathcal{S}_+} a(x).
         $$
         Let $v := \frac{1}{2^m}\sum_{x \in \mathcal{S}_+} (1 - a(x))$. The fixed seed-only distinguisher $D_f^R$ on $T \in \{[CT_m \mid \leftrightarrow_Q]\beta, \tau CT'_{n,p}\phi\}$ that outputs $1$ with probability $1 - a(x')$ on $x' \in \mathcal{S}_+$ (and $0$ otherwise) yields $\sum_{x \in \mathcal{S}_+} p_{X'}(x)(1 - a(x)) \le v + \varepsilon_A$; the same distinguisher $D_f^L$ on $S \in \{\alpha[CT_m \mid \leftrightarrow_Q], \phi CT'_{n,p}\sigma\}$ yields $v \le \sum_{x \in \mathcal{S}_+} p_X(x)(1 - a(x)) + \varepsilon_B \le \Pr[B_L = 1] + \varepsilon_B = p + \varepsilon_B$. Meanwhile $\sum_{x \in \mathcal{S}_+} (p_{X'}(x) - u(x)) \le \Pr[B_R = 1] = p$ and $\delta \sum_{x \in \mathcal{S}_+} a(x) = (1 - p)d(\frac{|\mathcal{S}_+|}{2^m} - v) \le (1 - p)d(1 - v)$. Hence
         $$
         \begin{aligned}
         \Pr\bigl[D''(\tau CT'_{n,p}\phi) = 1\bigr]
         &\;\le\; p + (1 - p)d + v\bigl(1 - (1 - p)d\bigr) + \varepsilon_A \\
         &\;\le\; 2p + (1 - p)^2 d + \bigl(1 - (1 - p)d\bigr)\varepsilon_B + \varepsilon_A.
         \end{aligned}
         $$
         Combining with (10) yields
         $$
         \varepsilon_{\mathrm{corr}} + \bigl(3 - (1 - p)d\bigr)\varepsilon_B + 2\varepsilon_A \;\ge\; 1 - 2p - (1 - p)^2 d.
         \tag{11b}
         $$
       - **Bound B (Good-seed bound, strictly positive for all $p \in (0, 1/2)$):** Let $p \in (0, 1/2)$ and $t := t_-(d) = \frac{1 + d - \sqrt{1 - 2d}}{2} \in (0, 3/4]$ (so $t^2 - (1 + d)t + d + \frac{d^2}{4} = 0$, $1 - t = \frac{(1 + \sqrt{1 - 2d})^2}{4} \ge \frac{1}{4}$, and $8 + d - 2t = 7 + \sqrt{1 - 2d}$). First note the elementary inequality
         $$
         1 - ab + d \min(a, b) \;\le\; t + (1 - t)(2 - a - b) \qquad \forall a, b \in [0, 1], \; \forall d \in (0, 1/2].
         \tag{11c}
         $$
         *Verification of (11c):* By symmetry assume $0 \le a \le b \le 1$. Then $F(a, b) := t + (1 - t)(2 - a - b) - (1 - ab + da) = (1 - t) - (1 - t + d)a - (1 - t)b + ab$ is affine in $b \in [a, 1]$, so its minimum over $b \in [a, 1]$ occurs at an endpoint: at $b = 1$, $F(a, 1) = (t - d)a = \frac{d^2}{2(1 - d + \sqrt{1 - 2d})} a \ge 0$; at $b = a$, $F(a, a) = a^2 - (2 - 2t + d)a + (1 - t) = \bigl(a - (1 - t + \frac{d}{2})\bigr)^2 \ge 0$ because its discriminant is $4[t^2 - (1 + d)t + d + \frac{d^2}{4}] = 0$.

         Now partition $\mathcal{S}_+ = \mathcal{G} \sqcup \mathcal{B}$ into good seeds $\mathcal{G} := \{x \in \mathcal{S}_+ : p_X(x) \ge (1 - p)2^{-m}\}$ and bad seeds $\mathcal{B} := \mathcal{S}_+ \setminus \mathcal{G}$.
         - *On $\mathcal{B}$:* The seed-only distinguisher outputting $1$ iff $X \in \mathcal{B}$ gives $\frac{|\mathcal{B}|}{2^m} - \sum_{x \in \mathcal{B}} p_X(x) \le \varepsilon_B$; since $p_X(x) < (1 - p)2^{-m}$ on $\mathcal{B}$, $p \frac{|\mathcal{B}|}{2^m} \le \varepsilon_B \implies \frac{|\mathcal{B}|}{2^m} \le \frac{\varepsilon_B}{p}$. Applying the same indicator distinguisher to $T$ yields
           $$
           \sum_{x \in \mathcal{B}} \Pr[Z = 1, \; X' = x] \;\le\; \sum_{x \in \mathcal{B}} p_{X'}(x) \;\le\; \frac{|\mathcal{B}|}{2^m} + \varepsilon_A \;\le\; \frac{\varepsilon_B}{p} + \varepsilon_A.
           $$
         - *On $\mathcal{G}$:* For every $x \in \mathcal{G}$ and $y' \in \{0, 1\}^n$, since $p_X(x) r(y', 0 \mid x) = \Pr^{\phi CT'_{n,p}\sigma}[X = x, Y_{\mathrm{box}} = y', B_L = 0] \le \frac{1 - p}{2^n}$ and $p_X(x) \ge (1 - p)2^{-m}$, we have $r(y', 0 \mid x) \le \frac{1 - p}{2^n p_X(x)} \le 2^{-(n-m)} = d$. Combining this with $q_R(x, y') \le \frac{1 - p}{2^n} \le d \, 2^{-m}$ yields
           $$
           \sum_{y' \in \{0,1\}^n} q_R(x, y') \, r(y', 0 \mid x)
           \;\le\; \min\bigl(d \, p_{X'}(x) b(x), \; d \, 2^{-m} a(x)\bigr).
           $$
           Let $e_{X'}(x) := (p_{X'}(x) - 2^{-m})_+ \ge 0$; the seed-only distinguisher testing $p_{X'}(x') > 2^{-m}$ gives $\sum_{x \in \{0,1\}^m} e_{X'}(x) \le \varepsilon_A$. Since $(p_{X'}(x) - u(x)) + u(x)(1 - a(x)) = p_{X'}(x)(1 - a(x)b(x))$, using $p_{X'}(x) \le 2^{-m} + e_{X'}(x)$, $0 \le 1 - a(x)b(x) \le 1$, $0 \le b(x) \le 1$, and $\min(w_1 + e, w_2) \le \min(w_1, w_2) + e$ in (11a), and then applying (11c), every $x \in \mathcal{G}$ satisfies
           $$
           \begin{aligned}
           \Pr[Z = 1, \; X' = x]
           &\;\le\; 2^{-m}\Bigl[1 - a(x)b(x) + d\min\bigl(a(x), b(x)\bigr)\Bigr] + (1 + d)e_{X'}(x) \\
           &\;\le\; 2^{-m}\Bigl[t + (1 - t)\bigl(1 - a(x)\bigr) + (1 - t)\bigl(1 - b(x)\bigr)\Bigr] + (1 + d)e_{X'}(x).
           \end{aligned}
           $$
           Summing over $x \in \mathcal{G}$, using $\frac{1}{2^m}\sum_{x \in \mathcal{S}_+}(1 - a(x)) \le p + \varepsilon_B$ (via $D_f^L$) and $\frac{1}{2^m}\sum_{x \in \{0,1\}^m}(1 - b(x)) \le \sum_{x \in \{0,1\}^m} p_{X'}(x)(1 - b(x)) + \varepsilon_A \le p + \varepsilon_A$ (via the analogous seed-only distinguisher $D_g^R$ on $T$ with $g(x') = 1 - b(x')$), and adding the bound on $\mathcal{B}$ gives
           $$
           \begin{aligned}
           \Pr\bigl[D''(\tau CT'_{n,p}\phi) = 1\bigr]
           &\;\le\; t + (1 - t)(2p + \varepsilon_A + \varepsilon_B) + (1 + d)\varepsilon_A + \frac{\varepsilon_B}{p} + \varepsilon_A \\
           &\;=\; 1 - (1 - 2p)(1 - t) + (3 + d - t)\varepsilon_A + \Bigl(1 - t + \frac{1}{p}\Bigr)\varepsilon_B.
           \end{aligned}
           $$
           Combining with (10) yields
           $$
           \varepsilon_{\mathrm{corr}} + (4 + d - t)\varepsilon_A + \Bigl(3 - t + \frac{1}{p}\Bigr)\varepsilon_B
           \;\ge\; (1 - 2p)(1 - t) \;>\; 0,
           \tag{11d}
           $$
           and setting $\varepsilon = \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$ in (11b) and (11d) yields the stated strictly positive universal bound for every $p \in [0, 1/2)$ (with Bound B already giving $\varepsilon \ge \frac{p(1 - 2p)}{4(7p + 1)} > 0$ for all $p \in (0, 1/2)$ and all $n > m \ge 1$). $\square$

- **Proof of Corollary 1c (General classical common randomness $[P_X] \to [P_Y]'$).** Replace $2^{-m}$ by $P_X(x)$ in $D_{\mathrm{seed}}$ and $D''([P_X \mid \leftrightarrow_Q]\beta)$ (both equal $\sum_{x \in \operatorname{supp}(P_X)} P_X(x) q(x)$), and replace $2^{-n}$ in Step 5 by $P_Y(y') \le \max_{y'} P_Y(y') = 2^{-H_\infty(P_Y)}$. Then
$$
\Pr\bigl[D''(\tau [P_Y]' \phi) = 1\bigr] \;\le\; 2^{-H_\infty(P_Y)} \sum_{x' \in \mathcal{S}_+} \sum_{y'} r(y' \mid x') \;=\; |\mathcal{S}_+| \, 2^{-H_\infty(P_Y)} \;\le\; |\operatorname{supp}(P_X)| \, 2^{-H_\infty(P_Y)},
$$
giving $4\varepsilon \ge 1 - |\operatorname{supp}(P_X)|\, 2^{-H_\infty(P_Y)}$. $\square$

- **Proof of Proposition 1 (Tightness bracket).** Partition $\{0, 1\}^m = H_0 \sqcup H_1$ into two disjoint halves of size $2^{m-1}$. Consider the 1-message classical protocol $(\alpha_{\mathrm{split}}, \beta_{\mathrm{split}})$: both parties query $X \in \{0, 1\}^m$ from $CT_m$; if $X \in H_0$, Alice samples $r \sim \operatorname{Unif}(\{0, 1\}^{n-m})$, sends $r$ to Bob, and both output $(X, r)$; if $X \in H_1$, Bob samples $r \sim \operatorname{Unif}(\{0, 1\}^{n-m})$, sends $r$ to Alice, and both output $(X, r)$.
  1. Clearly $\varepsilon_{\mathrm{corr}} = 0$.
  2. For dishonest Bob, define $\sigma_{\mathrm{split}}$ as follows: receive $Y = (y_{\le m}, y_{>m})$ from $CT'_n$, output $X = y_{\le m}$ on $B_{\mathrm{ct}}$; if $y_{\le m} \in H_0$, send $r = y_{>m}$ to Bob and deliver $Y$ to Alice (identical to the real world); if $y_{\le m} \in H_1$, receive $r' \in \{0, 1\}^{n-m}$ from Bob, deliver $Y$ to Alice if $r' = y_{>m}$ and abort ($\bot$) otherwise. Since $y_{>m} \sim \operatorname{Unif}(\{0, 1\}^{n-m})$ is independent of Bob's view $X = y_{\le m}$ whenever $y_{\le m} \in H_1$, for any strategy of Bob the two worlds agree whenever $y_{\le m} \in H_0$ (probability $1/2$) or $y_{\le m} \in H_1 \land r' = y_{>m}$ (probability $\frac{1}{2} 2^{-(n-m)}$), and differ otherwise; thus $\varepsilon_B = \frac{1 - 2^{-(n-m)}}{2}$. By symmetry, $\varepsilon_A = \frac{1 - 2^{-(n-m)}}{2}$.
  3. Allowing each honest party to independently abort with probability $p \in [0, 1)$ (so both abort if either aborts) gives $\varepsilon_{\mathrm{corr}} = 2p - p^2$ and $\varepsilon_A = \varepsilon_B = (1 - p)\Delta/2$ where $\Delta = 1 - 2^{-(n-m)}$. Balancing $2p - p^2 = (1 - p)\Delta/2$ gives $p = (4 + \Delta - \sqrt{16 + \Delta^2})/4$ and $\varepsilon = \frac{\Delta(\sqrt{16 + \Delta^2} - \Delta)}{8} < \frac{\Delta}{2}$ (at $n = m + 1$, $\varepsilon = \frac{1 - (9 - \sqrt{65})/8}{4} \approx 0.2207$). $\square$

---

## 4. Stronger Model: Synchronized / Both-Requested Coin Toss $CT_m^{\mathrm{sync}}$

As highlighted by Seiler and Maurer (2016, Section II.B), an even more adversarial-restricted (hence harder to rule out) model is the **synchronized / both-requested coin-toss resource $CT_m^{\mathrm{sync}}$** (the UC functionality $\mathcal{F}_{\mathrm{coin}}^m$ of Hofheinz, Müller-Quade, and Unruh 2006), which withholds the uniform $m$-bit string $X$ until **both** Alice and Bob send an activation command `flip` to $CT_m^{\mathrm{sync}}$. In this model, honest players can run an arbitrary **Phase 1** of quantum communication over $\leftrightarrow_Q$ (e.g., distributing entangled states or running multi-round quantum interactive subroutines) **before** $CT_m^{\mathrm{sync}}$ fires, and then run an arbitrary **Phase 2** of quantum communication after receiving $X$.

Why does Theorem 1 not directly cover arbitrary multi-round Phase 1? Because when both parties exchange quantum messages before $CT_m^{\mathrm{sync}}$ fires, $\phi CT'_n \sigma$ and $T$ are already entangled across $\leftrightarrow_Q$ at the moment $X$ and $X'$ are generated, so $D''$ cannot wait for $X'$ before running Phase 1 of $\phi CT'_n \sigma$. We establish two quantum impossibility theorems in this model — covering every fixed $m \ge 1$ (Theorem 2) and arbitrary one-sided quantum pre-communication with an $m$-independent constant (Theorem 3) — while noting explicitly that **two-sided pre-communication with growing $m$ is not settled**, since Theorem 2's lower bound $\frac{1 - 2^{-(n-m)}}{2^m + 2}$ tends to $0$ as $m \to \infty$.

### 4.1. Proof of Theorem 2 (Arbitrary Multi-Round Quantum Pre- and Post-Communication)

**Theorem 2.** Let $n > m \ge 1$. Consider any quantum protocol $\pi = (\alpha, \beta)$ constructing $CT'_n$ from $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ with errors $(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$, consisting of an arbitrary pre-communication phase (Phase 1, before $CT_m^{\mathrm{sync}}$ is invoked at a synchronized trigger boundary — or at an adaptive stopping time if early `flip` silently arms $CT_m^{\mathrm{sync}}$) and an arbitrary post-communication phase (Phase 2, after $CT_m^{\mathrm{sync}}$ delivers $X$). Then
$$
\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2^m \varepsilon_A \;\ge\; 1 - 2^{-(n-m)},
\qquad
\varepsilon_{\mathrm{corr}} + \varepsilon_A + 2^m \varepsilon_B \;\ge\; 1 - 2^{-(n-m)},
$$
and consequently
$$
\varepsilon \;=\; \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B) \;\ge\; \frac{1 - 2^{-(n-m)}}{2^m + 2} \;>\; 0.
$$

*Proof.* Define the distinguisher $D'$ on $S \in \bigl\{\alpha [CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q], \, \phi CT'_n \sigma\bigr\}$ as follows: $D'$ activates Alice's outer interface (`get`), internally emulates honest $\beta$, coherently forwards all Phase-1 quantum messages between $S$ and $\beta$, triggers `flip` on $S$'s $CT_m^{\mathrm{sync}}$ port when $\beta$ triggers `flip`, feeds the resulting classical string $X \in \{0, 1\}^m$ to $\beta$ as $\beta$'s $CT_m^{\mathrm{sync}}$ output (aborting with $Z = 0$ if $X = \bot$), coherently forwards all Phase-2 quantum messages between $S$ and $\beta$, and outputs $Z = 1$ iff $Y = Y' \in \{0, 1\}^n$. On $S = \alpha[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$, $D'(S)$ reproduces the honest protocol exactly, so by correctness and security against dishonest Bob,
$$
\Pr\bigl[D'(\phi CT'_n \sigma) = 1\bigr] \;\ge\; 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B.
\tag{12}
$$

Next, define the unconditioned post-selection distinguisher $D_{\mathrm{post}}$ connecting to $T \in \bigl\{[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta, \, \tau CT'_n \phi\bigr\}$: $D_{\mathrm{post}}$ activates Bob's outer interface (`get`), internally runs $\phi CT'_n \sigma$ (activating its left interface with `get`), coherently forwards all Phase-1 quantum messages between $\phi CT'_n \sigma$ and $T$, triggers `flip` on both $\sigma$'s $CT_m^{\mathrm{sync}}$ port (receiving $X \in \{0, 1\}^m \cup \{\bot\}$) and $T$'s $CT_m^{\mathrm{sync}}$ port (receiving $X' \in \{0, 1\}^m \cup \{\bot\}$), coherently forwards all Phase-2 quantum messages if $X = X' \in \{0, 1\}^m$ (and halts with $Z = 0$ otherwise), and finally outputs $Z = 1$ iff $X = X' \in \{0, 1\}^m$ and $Y = Y' \in \{0, 1\}^n$.

1. **On $T = [CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta$:** The right resource $CT_m^{\mathrm{sync}}$ generates $X' \sim \operatorname{Unif}(\{0, 1\}^m)$ independently of Phase 1 and of $\sigma$'s response $X$. Conditioned on $X' = x$ (probability $2^{-m}$), on the branch $X = x$ both $\sigma$ and $\beta$ receive the identical string $x$, so their joint Phase-2 evolution is mathematically identical to the branch $X = x$ of $D'(\phi CT'_n \sigma)$. Summing over $x \in \{0, 1\}^m$ gives
$$
\begin{aligned}
\Pr\bigl[D_{\mathrm{post}}([CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta) = 1\bigr]
&\;=\; \sum_{x \in \{0,1\}^m} \Pr[X' = x] \, \Pr^{D'(\phi CT'_n \sigma)}\bigl[X = x \text{ and } Y = Y' \in \{0,1\}^n\bigr] \\
&\;=\; 2^{-m} \, \Pr\bigl[D'(\phi CT'_n \sigma) = 1\bigr] \;\ge\; 2^{-m}(1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B).
\end{aligned}
\tag{13}
$$
2. **On $T = \tau CT'_n \phi$:** The immutable classical registers $Y_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ (inside the left $CT'_n$) and $Y'_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ (inside the right $CT'_n$) are mutually independent and never altered by $\sigma$ or $\tau$. Since $Z = 1$ implies $Y = Y_{\mathrm{box}} = Y'_{\mathrm{box}} = Y'$,
$$
\Pr\bigl[D_{\mathrm{post}}(\tau CT'_n \phi) = 1\bigr] \;\le\; \Pr[Y_{\mathrm{box}} = Y'_{\mathrm{box}}] \;=\; 2^{-n}.
\tag{14}
$$

By security against dishonest Alice ($[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta \approx_{\varepsilon_A} \tau CT'_n \phi$), subtracting (14) from (13) yields
$$
2^{-m}(1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B) - 2^{-n} \;\le\; \varepsilon_A
\quad\Longleftrightarrow\quad
\varepsilon_{\mathrm{corr}} + \varepsilon_B + 2^m \varepsilon_A \;\ge\; 1 - 2^{-(n-m)}.
$$
Swapping Alice and Bob gives $\varepsilon_{\mathrm{corr}} + \varepsilon_A + 2^m \varepsilon_B \ge 1 - 2^{-(n-m)}$, whence $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$. In particular, at $m = 1$, $\varepsilon \ge \frac{1 - 2^{-(n-1)}}{4} \ge \frac{1}{8}$. $\square$

### 4.2. Proof of Theorem 3 (One-Sided Quantum Pre-Communication via Uhlmann's Theorem and Quantum No-Signaling)

A natural quantum attempt to circumvent classical barriers in the synchronized model $CT_m^{\mathrm{sync}}$ is **pre-seed entanglement distribution**: in Phase 1, Alice prepares a large entangled state (such as $N$ EPR pairs $|\Phi^+\rangle^{\otimes N}$ or BB84 states) and sends Bob's halves $M_1$ to Bob; then $CT_m^{\mathrm{sync}}$ delivers an $m$-bit random challenge $X$ used in Phase 2 to self-test the entanglement (e.g., cut-and-choose $X$-basis tests) and extract $n > m$ shared bits. Theorem 3 proves that **every** such one-sided pre-communication quantum protocol — with arbitrary Hilbert-space dimension for $M_1$ and arbitrary multi-round quantum post-communication — incurs a universal constant composable error independent of $m$, $n$, and the number of post-communication rounds.

**Theorem 3.** Let $n > m \ge 1$, and let $\pi = (\alpha, \beta)$ construct $CT'_n$ from $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ with errors $(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$. Suppose that during Phase 1 (before $CT_m^{\mathrm{sync}}$ fires), only Alice sends a quantum register $M_1$ to Bob (while Bob sends no messages prior to `flip`), followed by arbitrary multi-round quantum communication in Phase 2. Then with $\Delta := 1 - 2^{-(n-m)} \ge \frac{1}{2}$,
$$
\varepsilon_{\mathrm{corr}} + \varepsilon_A + \varepsilon_B + \sqrt{2\varepsilon_B - \varepsilon_B^2} \;\ge\; \Delta,
$$
and therefore
$$
\varepsilon \;=\; \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)
\;\ge\; \frac{1 + 3\Delta - \sqrt{1 + 6\Delta - \Delta^2}}{10}
\;\ge\; \frac{5 - \sqrt{15}}{20} \;\approx\; 0.05635.
$$
(If Bob instead sends the Phase-1 register, the same bound holds with $\varepsilon_A$ and $\varepsilon_B$ interchanged.)

*Proof.* Purify Alice's Phase-1 state preparation in $\alpha$ to a normalized pure state $|\Psi^{\mathrm{real}}\rangle_{E_0 M_1}$, where $M_1$ is sent to Bob and $E_0$ is Alice's local quantum memory (including any purifying ancilla). Let $\rho^{\mathrm{real}}_{M_1} := \operatorname{Tr}_{E_0}(|\Psi^{\mathrm{real}}\rangle\langle\Psi^{\mathrm{real}}|)$ and $\rho^{\mathrm{real}}_{E_0} := \operatorname{Tr}_{M_1}(|\Psi^{\mathrm{real}}\rangle\langle\Psi^{\mathrm{real}}|)$. Right after `flip` (with no channel input from Bob yet), the state visible at Bob's interface of $\alpha [CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ is
$$
\rho^{\mathrm{real}}_{M_1 X} \;=\; \frac{1}{2^m} \sum_{x \in \{0,1\}^m} |x\rangle\langle x|_X \otimes \rho^{\mathrm{real}}_{M_1}.
$$

Consider the ideal system $\phi CT'_n \sigma$ after Alice's outer interface receives `get` and Bob's $CT_m^{\mathrm{sync}}$ port receives `flip` (with zero channel input from Bob). Its joint state on $(X, M_1, Y_{\mathrm{box}}, F_{\mathrm{out}}, R_\sigma)$ is a classical-quantum state
$$
\rho^\sigma_{X M_1 Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma}
\;=\; \sum_{x \in \{0,1\}^m \cup \{\bot\}} |x\rangle\langle x|_X \otimes \tilde{\rho}^{(x)}_{M_1 Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma},
$$
where $\operatorname{Tr}(\tilde{\rho}^{(x)}) = p_X(x)$ and each $\tilde{\rho}^{(x)}$ is block-diagonal in the immutable classical register $Y_{\mathrm{box}} \in \{0, 1\}^n$. Introducing a purifying ancilla $A_\sigma$ (sufficiently large that $\dim(E_2') \ge \dim(E_0)$, where $E_2' := Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma A_\sigma$) and a classical copy register $\bar{X}'$, we purify $\rho^\sigma$ to the normalized pure state
$$
|\Psi_2\rangle_{X \bar{X}' M_1 E_2'} \;=\; \sum_{x \in \{0,1\}^m \cup \{\bot\}} |x\rangle_X |x\rangle_{\bar{X}'} \otimes |\Phi^{(x)}\rangle_{M_1 E_2'},
$$
so that $\operatorname{Tr}_{A_\sigma}(|\Phi^{(x)}\rangle\langle\Phi^{(x)}|) = \tilde{\rho}^{(x)}_{M_1 Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma}$ and $\tilde{\rho}^{(x)}_{M_1} := \operatorname{Tr}_{E_2'}(|\Phi^{(x)}\rangle\langle\Phi^{(x)}|)$ satisfies $\rho^\sigma_{M_1 X} = \sum_x |x\rangle\langle x|_X \otimes \tilde{\rho}^{(x)}_{M_1}$.

**Step 1: Uhlmann isometry from Phase-1 indistinguishability.** Consider the Phase-1-only distinguisher $D_0$ on $S \in \{\alpha [CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q], \, \phi CT'_n \sigma\}$ that sends `get` (left) and `flip` (right), receives $(M_1, X)$, and performs the optimal Helstrom measurement distinguishing $\rho^{\mathrm{real}}_{M_1 X}$ from $\rho^\sigma_{M_1 X}$. By security against dishonest Bob,
$$
\frac{1}{2}\bigl\| \rho^{\mathrm{real}}_{M_1 X} - \rho^\sigma_{M_1 X} \bigr\|_1 \;\le\; \varepsilon_B.
$$
By the Fuchs–van de Graaf inequality $F(\rho, \sigma) := \|\sqrt{\rho}\sqrt{\sigma}\|_1 \ge 1 - \frac{1}{2}\|\rho - \sigma\|_1$ and block-diagonality in $X$ (noting that $\rho^{\mathrm{real}}_{M_1 X}$ has zero weight on $X = \bot$),
$$
\sum_{x \in \{0,1\}^m} \frac{1}{\sqrt{2^m}} \, F\bigl(\rho^{\mathrm{real}}_{M_1}, \, \tilde{\rho}^{(x)}_{M_1}\bigr)
\;=\; F\bigl(\rho^{\mathrm{real}}_{M_1 X}, \, \rho^\sigma_{M_1 X}\bigr) \;\ge\; 1 - \varepsilon_B.
\tag{15}
$$
For each $x \in \{0, 1\}^m$, $|\Psi^{\mathrm{real}}\rangle_{M_1 E_0}$ purifies $\rho^{\mathrm{real}}_{M_1}$ and $|\Phi^{(x)}\rangle_{M_1 E_2'}$ purifies the subnormalized operator $\tilde{\rho}^{(x)}_{M_1}$. By Uhlmann's theorem (applied to $|\Phi^{(x)}\rangle/\sqrt{p_X(x)}$ when $p_X(x) > 0$, and choosing any isometry when $p_X(x) = 0$), there exists a local **isometry** $V_x : E_0 \to E_2'$ such that
$$
\langle \Phi^{(x)} | (I_{M_1} \otimes V_x) | \Psi^{\mathrm{real}} \rangle \;=\; F\bigl(\rho^{\mathrm{real}}_{M_1}, \, \tilde{\rho}^{(x)}_{M_1}\bigr) \;\ge\; 0.
$$
Define the normalized pure state
$$
|\widetilde{\Psi}_1\rangle_{X \bar{X}' M_1 E_2'}
\;:=\; \frac{1}{\sqrt{2^m}} \sum_{x \in \{0,1\}^m} |x\rangle_X |x\rangle_{\bar{X}'} \otimes (I_{M_1} \otimes V_x) |\Psi^{\mathrm{real}}\rangle_{M_1 E_0}.
$$
By (15), $\langle \Psi_2 | \widetilde{\Psi}_1 \rangle = F(\rho^{\mathrm{real}}_{M_1 X}, \rho^\sigma_{M_1 X}) \ge 1 - \varepsilon_B$. The exact trace distance between pure states therefore yields
$$
\frac{1}{2}\bigl\| |\widetilde{\Psi}_1\rangle\langle\widetilde{\Psi}_1| - |\Psi_2\rangle\langle\Psi_2| \bigr\|_1
\;=\; \sqrt{1 - |\langle \Psi_2 | \widetilde{\Psi}_1 \rangle|^2}
\;\le\; \sqrt{1 - (1 - \varepsilon_B)^2}
\;=\; \sqrt{2\varepsilon_B - \varepsilon_B^2}.
$$
Tracing out $(\bar{X}', A_\sigma)$ and dephasing $X$ (all CPTP maps) yields the local CPTP channel $\mathcal{V}_x(\cdot) := \operatorname{Tr}_{A_\sigma}(V_x (\cdot) V_x^\dagger)$ from $\mathcal{L}(E_0)$ to $\mathcal{L}(Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma)$ satisfying
$$
\frac{1}{2}\Bigl\|
\frac{1}{2^m} \sum_{x \in \{0,1\}^m} |x\rangle\langle x|_X \otimes (\operatorname{id}_{M_1} \otimes \mathcal{V}_x)\bigl(|\Psi^{\mathrm{real}}\rangle\langle\Psi^{\mathrm{real}}|\bigr)
\;-\; \rho^\sigma_{X M_1 Y_{\mathrm{box}} F_{\mathrm{out}} R_\sigma}
\Bigr\|_1 \;\le\; \sqrt{2\varepsilon_B - \varepsilon_B^2}.
\tag{16}
$$

**Step 2: Uhlmann-switching distinguisher $D''_{\mathrm{1rnd}}$ against dishonest Alice.** Define $D''_{\mathrm{1rnd}}$ connecting to $T \in \bigl\{[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta, \, \tau CT'_n \phi\bigr\}$:
1. $D''_{\mathrm{1rnd}}$ prepares $|\Psi^{\mathrm{real}}\rangle_{E_0 M_1}$, sends $M_1$ to $T$'s $A_{\mathrm{ch}}$ port, activates Bob's outer interface (`get`), and sends `flip` to $T$'s $CT_m^{\mathrm{sync}}$ port.
2. $D''_{\mathrm{1rnd}}$ receives classical $X' \in \{0, 1\}^m \cup \{\bot\}$ from $T$'s $CT_m^{\mathrm{sync}}$ port. If $X' = \bot$, it outputs $Z = 0$ and halts.
3. If $X' = x' \in \{0, 1\}^m$, $D''_{\mathrm{1rnd}}$ applies the local CPTP map $\mathcal{V}_{x'}$ to its own register $E_0$ (producing $(Y_{\mathrm{box}}, F_{\mathrm{out}}, R_\sigma)$), and then executes Phase 2 of $\phi CT'_n \sigma$ coherently with $T$ over $\leftrightarrow_Q$.
4. Finally, $D''_{\mathrm{1rnd}}$ outputs $Z = 1$ iff $Y = Y' \in \{0, 1\}^n$.

On $T = [CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta$, Bob's local Phase-1 operation on $M_1$ commutes with $\mathcal{V}_{X'}$ on $E_0$, and $X' \sim \operatorname{Unif}(\{0, 1\}^m)$ is independent of $|\Psi^{\mathrm{real}}\rangle_{E_0 M_1}$. By (16) and contractivity of trace distance under Bob's Phase-1 map and the entire Phase-2 CPTP interaction, the acceptance probability differs from $\Pr[D'(\phi CT'_n \sigma) = 1]$ by at most $\sqrt{2\varepsilon_B - \varepsilon_B^2}$. Combining with (12) and security against dishonest Alice yields
$$
\Pr\bigl[D''_{\mathrm{1rnd}}(\tau CT'_n \phi) = 1\bigr]
\;\ge\; \Pr\bigl[D''_{\mathrm{1rnd}}([CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]\beta) = 1\bigr] - \varepsilon_A
\;\ge\; 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B - \sqrt{2\varepsilon_B - \varepsilon_B^2} - \varepsilon_A.
\tag{17}
$$

**Step 3: Upper bound via quantum no-signaling operator dominance.** In $D''_{\mathrm{1rnd}}(\tau CT'_n \phi)$, the right $CT'_n \phi$ samples $Y'_{\mathrm{box}} \sim \operatorname{Unif}(\{0, 1\}^n)$ independently of $|\Psi^{\mathrm{real}}\rangle_{E_0 M_1}$. Conditioned on $Y'_{\mathrm{box}} = y'$, $\tau$ receives $M_1$ and applies a quantum instrument $\{\mathcal{E}^{(y')}_{x'}\}_{x' \in \{0,1\}^m \cup \{\bot\}}$ to $M_1$ to produce $X' = x'$ (sending nothing back to $D''_{\mathrm{1rnd}}$ prior to outputting $X'$). Define the subnormalized post-measurement state on Alice's untouched register $E_0$:
$$
\sigma_{E_0}^{(y', x')} \;:=\; \operatorname{Tr}_{M_1 R_\tau}\!\Bigl[\bigl(I_{E_0} \otimes \mathcal{E}^{(y')}_{x'}\bigr)\bigl(|\Psi^{\mathrm{real}}\rangle\langle\Psi^{\mathrm{real}}|_{E_0 M_1}\bigr)\Bigr] \;\ge\; 0.
$$
Because $\sum_{x' \in \{0,1\}^m \cup \{\bot\}} \mathcal{E}^{(y')}_{x'}$ is trace-preserving on $M_1$ (quantum no-signaling!),
$$
\sum_{x' \in \{0,1\}^m} \sigma_{E_0}^{(y', x')}
\;\le\; \sum_{x' \in \{0,1\}^m \cup \{\bot\}} \sigma_{E_0}^{(y', x')}
\;=\; \rho^{\mathrm{real}}_{E_0}
\qquad \forall y' \in \{0, 1\}^n.
$$
In particular, $\sigma_{E_0}^{(y', x')} \le \rho^{\mathrm{real}}_{E_0}$ in the Loewner (positive semidefinite) order for every $y' \in \{0, 1\}^n$ and every $x' \in \{0, 1\}^m$. Since $\mathcal{V}_{x'}$ is completely positive and trace-preserving, $\mathcal{V}_{x'}(\sigma_{E_0}^{(y', x')}) \le \mathcal{V}_{x'}(\rho^{\mathrm{real}}_{E_0})$ for every $(y', x')$. Letting $\Pi_{Y_{\mathrm{box}} = y'} := |y'\rangle\langle y'|_{Y_{\mathrm{box}}} \otimes I_{F_{\mathrm{out}} R_\sigma}$ (which sums over $y' \in \{0, 1\}^n$ to the identity operator) and noting again that Phase 2 never alters the classical registers $Y_{\mathrm{box}}$ or $Y'_{\mathrm{box}}$,
$$
\begin{aligned}
\Pr\bigl[D''_{\mathrm{1rnd}}(\tau CT'_n \phi) = 1\bigr]
&\;\le\; \Pr\bigl[X' \in \{0,1\}^m \text{ and } Y_{\mathrm{box}} = Y'_{\mathrm{box}}\bigr] \\
&\;=\; \frac{1}{2^n} \sum_{y' \in \{0,1\}^n} \sum_{x' \in \{0,1\}^m} \operatorname{Tr}\!\Bigl[\Pi_{Y_{\mathrm{box}} = y'} \, \mathcal{V}_{x'}\bigl(\sigma_{E_0}^{(y', x')}\bigr)\Bigr] \\
&\;\le\; \frac{1}{2^n} \sum_{y' \in \{0,1\}^n} \sum_{x' \in \{0,1\}^m} \operatorname{Tr}\!\Bigl[\Pi_{Y_{\mathrm{box}} = y'} \, \mathcal{V}_{x'}\bigl(\rho^{\mathrm{real}}_{E_0}\bigr)\Bigr] \\
&\;=\; \frac{1}{2^n} \sum_{x' \in \{0,1\}^m} \operatorname{Tr}\!\Bigl[\Bigl(\sum_{y' \in \{0,1\}^n} \Pi_{Y_{\mathrm{box}} = y'}\Bigr) \mathcal{V}_{x'}\bigl(\rho^{\mathrm{real}}_{E_0}\bigr)\Bigr] \\
&\;=\; \frac{1}{2^n} \sum_{x' \in \{0,1\}^m} \operatorname{Tr}\!\bigl[\rho^{\mathrm{real}}_{E_0}\bigr]
\;=\; \frac{2^m}{2^n} \;=\; 2^{-(n-m)}.
\end{aligned}
\tag{18}
$$

Combining (17) and (18) gives $\varepsilon_{\mathrm{corr}} + \varepsilon_A + \varepsilon_B + \sqrt{2\varepsilon_B - \varepsilon_B^2} \ge \Delta := 1 - 2^{-(n-m)}$. Setting $\varepsilon = \max(\varepsilon_{\mathrm{corr}}, \varepsilon_A, \varepsilon_B)$ yields $3\varepsilon + \sqrt{2\varepsilon - \varepsilon^2} \ge \Delta$. Since $g(\varepsilon) := 3\varepsilon + \sqrt{2\varepsilon - \varepsilon^2}$ is strictly increasing on $[0, 1]$ with $g(0) = 0$ and $g(\Delta/3) > \Delta$, solving $3\varepsilon + \sqrt{2\varepsilon - \varepsilon^2} = \Delta \iff 10\varepsilon^2 - (2 + 6\Delta)\varepsilon + \Delta^2 = 0$ yields the unique root in $(0, \Delta/3)$:
$$
\varepsilon \;\ge\; \frac{1 + 3\Delta - \sqrt{1 + 6\Delta - \Delta^2}}{10}.
$$
This expression is strictly increasing in $\Delta \in [\frac{1}{2}, 1)$; at $\Delta = \frac{1}{2}$ ($n = m + 1$) it evaluates to $\frac{5 - \sqrt{15}}{20} \approx 0.0563508$. $\square$

**Remark (Scope of the synchronized both-requested model — growing-$m$ open problem).** In the synchronized/both-requested model $CT_m^{\mathrm{sync}}$, Theorem 2 rules out vanishing error for every fixed $m \ge 1$ and $n > m$ across all multi-round two-sided pre-communication protocols ($\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2}$, matching $\frac{1}{8}$ at $m = 1$), and Theorem 3 establishes an $(m, n)$-independent constant bound for arbitrary one-sided quantum pre-communication. However, because $\frac{1 - 2^{-(n-m)}}{2^m + 2} \to 0$ as $m \to \infty$, **two-sided pre-communication with growing $m$ in the synchronized both-requested seed model is not settled** (obtaining a bound that is simultaneously independent of both $m$ and the number of pre-communication rounds for arbitrary two-sided pre-communication remains open even in the classical setting; see Seiler and Maurer 2016, Section II.B).

---

## 5. Concrete Quantum Protocol Audits and Numerical Verification

To illustrate the quantum mechanisms behind Theorems 1–3 and Corollary 1b and verify every algebraic and quantum-information step independently, `verify_all.py` executes seven standalone numerical and exact density-matrix checks (all recorded in `verification_output.txt`):

1. **Analytical bounds & tightness identities (Test 1):** Verifies Theorems 1–3, Corollary 1b (Parts I and II, including the exact algebraic identities $1 - t_-(d) = (1 + \sqrt{1 - 2d})^2 / 4$ and $8 + d - 2t_-(d) = 7 + \sqrt{1 - 2d}$), and Proposition 1 across $1 \le m \le 6$, $m < n \le m + 5$, confirming the exact quadratic residual of Theorem 3 is $< 10^{-16}$.
2. **Negative control at $n = m$ (Test 2):** Confirms that the trivial protocol ($Y = Y' = X$) achieves $\varepsilon_{\mathrm{corr}} = \varepsilon_A = \varepsilon_B = 0$ and saturates $\Pr[D''(\tau CT'_m \phi) = 1] = 1 = 2^{-(m-m)}$ with zero contradiction.
3. **Protocol Q1 — EPR basis switching (Test 3):** Alice prepares $|\Phi^+\rangle^{\otimes n}_{AB}$ and sends $B$ to Bob; $CT_1$ selects $X \in \{0, 1\}$ ($Z^{\otimes n}$ vs $X^{\otimes n}$ measurement). Exact density-matrix evaluation for $(m, n) \in \{(1, 2), (1, 3)\}$ confirms $\varepsilon_{\mathrm{corr}} = 0$ and $\varepsilon_B = 0$ (exact simulator $\sigma$ sends $|Y\rangle_{\text{basis } X}$), while the optimal quantum simulator $\tau$ for dishonest Alice achieves $\varepsilon_A = 1 - \frac{1 + \sqrt{1 - 2^{-n}}}{2^n}$ ($0.533494$ for $n = 2$ and $0.758073$ for $n = 3$), strictly above the asymmetric bound $1 - 2^{-(n-m)}$ ($0.5$ and $0.75$).
4. **Protocol Q2 — Two-round pre-communication EPR + classical XOR mask (Test 4):** Alice sends $2^m$ blocks of $n$ EPR halves in Round 1, Bob sends uniform $b \in \{0, 1\}^n$ in Round 2, $CT_m^{\mathrm{sync}}$ outputs $X$, and both measure block $X$ in $Z$ to output $Y = Y_1 \oplus b$. Exact density-matrix evaluation over random entangled attacks for $(m, n) = (1, 2)$ confirms $\varepsilon_{\mathrm{corr}} = 0$ and $\varepsilon_A = 0$ (deferred measurement commutes with Bob's $Z$-measurement on block $X$), while even an omniscient simulator $\sigma$ cannot beat $\Pr[Y' = Y] \le 2^m/2^n = 1/2$, confirming $\varepsilon_B \ge 1/2$.
5. **Theorem 1 quantum-comb chain audit (Test 5):** Audits all four distinguishers $(D, D', D_{\mathrm{seed}}, D'')$ across 100 randomized entangled quantum protocols and randomized quantum simulators (including non-uniform $p_X$, zero-support branches $p_X(x) = 0$, nonzero stall probability $p_X(\bot) > 0$, and coherent post-seed quantum interactions with abort/delivery POVMs), confirming exact equality of the chain identities ($0.000\times 10^0$ discrepancy) and $\Pr[D''(\tau CT'_n \phi) = 1] \le 2^{-(n-m)}$ in every trial.
6. **Theorem 3 Uhlmann-isometry & no-signaling audit (Test 6):** Explicitly computes SVD-based Uhlmann isometries $V_x$ across 60 random entangled pre-communication states and adversarial $y'$-dependent quantum instruments, verifying $\|V_x^\dagger V_x - I\| \le 2.4 \times 10^{-15}$, $|\langle\Phi^{(x)}|(I \otimes V_x)|\Psi^{\mathrm{real}}\rangle - F| \le 3.0 \times 10^{-15}$, pure-state trace distance $\le \sqrt{2\varepsilon_B - \varepsilon_B^2}$, and no-signaling bound $\Pr[Y_{\mathrm{box}} = Y'_{\mathrm{box}}] \le 2^{-(n-m)}$.
7. **Corollary 1b biased coin-toss audit (Test 7):** Explicitly verifies (a) the $p = 1/2$ unrestricted counterexample ($X = B_L, X' = 1 - B_R \implies B_L = 1 - B_R$, $\Pr[D''(\tau CT'_{n,1/2}\phi) = 1] = 1$) and exact zero composable error ($\varepsilon_{\mathrm{corr}} = \varepsilon_A = \varepsilon_B = 0$) of the seed-chosen dictator protocol for $p \in \{0.5, 0.7, 0.9\}$ against random entangled quantum attacks; (b) 80 randomized trials of coin-oblivious simulators across $p \in \{0.1, 0.25, 0.5, 0.75\}$ confirming Part I's $(1 - p)^2(1 - 2^{-(n-m)})$ bound; and (c) dense-grid verification of Lemma (11c) plus 100 randomized trials of unrestricted coin-dependent simulators (including maximally anti-correlated bias-seed couplings) across $p \in \{0.05, 0.2, 0.35, 0.45, 0.49\}$ confirming Part II's Bounds (11b) and (11d).

---

## 6. References

1. C. Portmann and R. Renner, *Security in Quantum Cryptography*, Rev. Mod. Phys. **94**, 025008 (2022), `arXiv:2102.00021`.
2. G. Seiler and U. Maurer, *On the Impossibility of Information-Theoretic Composable Coin Toss Extension*, Proc. 2016 IEEE International Symposium on Information Theory (ISIT 2016), pp. 3058–3061 (2016).
3. D. Hofheinz, J. Müller-Quade, and D. Unruh, *On the (Im-)Possibility of Extending Coin Toss*, EUROCRYPT 2006, LNCS 4004, pp. 504–521 (2006); full version in *Journal of Cryptology* (2018).
4. U. Maurer and R. Renner, *Abstract Cryptography*, Proc. Innovations in Computer Science (ICS 2011), pp. 1–21 (2011).
5. G. Demay and U. Maurer, *Common Randomness Amplification: A Constructive View*, Proc. 2012 IEEE Information Theory Workshop (ITW 2012), pp. 35–39 (2012).
6. G. Demay and U. Maurer, *Unfair Coin Tossing*, Proc. 2013 IEEE International Symposium on Information Theory (ISIT 2013), pp. 1556–1560 (2013).
7. V. Vilasini, C. Portmann, and L. del Rio, *Composable Security in Relativistic Quantum Cryptography*, New J. Phys. **21**, 043057 (2019), `arXiv:1708.00433`.
8. G. Chiribella, G. M. D'Ariano, and P. Perinotti, *Theoretical Framework for Quantum Networks*, Phys. Rev. A **80**, 022339 (2009); G. Gutoski and J. Watrous, *Toward a General Theory of Quantum Games*, STOC 2007, pp. 565–574 (2007); C. Portmann, C. Matt, U. Maurer, R. Renner, and B. Tackmann, *Causal Boxes: Quantum Information-Processing Systems Closed under Composition*, IEEE Trans. Inf. Theory **63**(5), 3277–3305 (2017).
