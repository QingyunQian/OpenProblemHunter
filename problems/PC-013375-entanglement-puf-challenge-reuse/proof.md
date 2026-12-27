# Complete Resolution of PC-13375 (PC-013375): Reuse of Enrollment Challenges in Entanglement-Based PUF Authentication

## 1. Problem Statement, Protocol Models, and Summary of Results

We settle the challenge-reuse security of both entanglement-based hybrid PUF authentication protocols introduced by Goswami, Doosti, and Kashefi (`arXiv:2504.11552`, published in *Quantum Science and Technology*, DOI `10.1088/2058-9565/aea927`), contextualized against the prepare-and-measure hybrid locked PUF (HLPUF) framework of Chakraborty, Doosti, and Kashefi (`arXiv:2110.09469`, *Quantum* 7, 1014 (2023)) and the quantum-network authentication review of Battarbee, Goswami, Kashefi, and Doosti (`arXiv:2606.30636`).

### 1.1 Exact Specification of Both Protocols (`arXiv:2504.11552`)

In both variants, a classical physical unclonable function (CPUF) $f : \{0,1\}^n \to \{0,1\}^L$ is enrolled during setup so that the verifier $\mathcal{V}$ stores a classical database $\mathsf{DB} = \{(x_i, f(x_i))\}_{i=1}^d$ and transfers the hardware device to the prover $\mathcal{P}$. Following `arXiv:2504.11552`, each bit of $y = f(x)$ for an unseen enrolled challenge $x \in \mathsf{DB}$ is modeled as independent with $p$-randomness bias $\delta \in [0, 1/2)$, meaning
$$
\Pr[y_j = 0] = p_0 := \frac{1}{2} + \delta, \qquad \Pr[y_j = 1] = p_1 := \frac{1}{2} - \delta.
$$
We study repeated authentication sessions $s = 1, \dots, k+1$ that all reuse the **same enrolled challenge** $x$ (hence the same fixed secret response $y = f(x)$), supplying fresh entanglement for each session. (Note: `arXiv:2504.11552` writes `j=0 to j=m` in pseudocode alongside $m$-bit strings $a^1\cdots a^m$ and writes "$2^m$-bit output" in prose when $2m$ bits encode $m$ bipartite pairs; we use the standard 1-indexed notation $j \in \{1, \dots, m\}$ matching all single-session security bounds in `arXiv:2504.11552`.)

- **Protocol 1 (Offline Bell-Pair Protocol, `arXiv:2504.11552`, Sec. IV):**
  The CPUF has output length $L = m$, giving $y = f(x) = (y_1, \dots, y_m) \in \{0,1\}^m$. For each session $s$, $\mathcal{V}$ and $\mathcal{P}$ hold $m$ fresh bipartite qubit pairs on registers $(V^{(s)}, P^{(s)}) = (V_1^{(s)}\cdots V_m^{(s)}, P_1^{(s)}\cdots P_m^{(s)})$, ideally $|\Phi^+\rangle^{\otimes m}$ where $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle) = \frac{1}{\sqrt{2}}(|++\rangle + |--\rangle)$.
  1. $\mathcal{V}$ sends $x$ to $\mathcal{P}$ over a public classical channel.
  2. $\mathcal{P}$ queries the local CPUF for $y = f(x)$, measures each qubit $P_j^{(s)}$ in basis $Z = \{|0\rangle, |1\rangle\}$ if $y_j = 0$ or basis $X = \{|+\rangle, |-\rangle\}$ if $y_j = 1$, obtains $a^{(s)} = (a_1^{(s)}, \dots, a_m^{(s)}) \in \{0,1\}^m$, and sends $a^{(s)}$ to $\mathcal{V}$ over the public classical channel.
  3. $\mathcal{V}$ measures each $V_j^{(s)}$ in basis $y_j$, obtains $b^{(s)} = (b_1^{(s)}, \dots, b_m^{(s)})$, and **accepts** iff $a^{(s)} = b^{(s)}$ (otherwise **rejects**).

- **Protocol 2 (Online HEPUF Protocol, `arXiv:2504.11552`, Secs. III & V):**
  The CPUF has output length $L = 2m$, parsed as $y = f(x) = y^1 \| y^2$ with $y^1, y^2 \in \{0,1\}^m$. After one-time enrollment ($\mathtt{mode} = 0$, irreversibly disabled thereafter), $\mathcal{P}$ holds the Hybrid Entangled PUF (HEPUF). For each session $s$:
  1. $\mathcal{V}$ sends $x$ to $\mathcal{P}$ over a public classical channel.
  2. $\mathcal{P}$ invokes HEPUF in $\mathtt{mode} = 1$ on $x$: internally it computes $y = y^1 \| y^2$, prepares $m$ fresh bipartite states
     $$
     |\Psi^{y_j^2}\rangle_{V_j P_j} := \begin{cases} |\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle) & \text{if } y_j^2 = 0, \\ |\Psi^-\rangle = \frac{1}{\sqrt{2}}(|01\rangle - |10\rangle) & \text{if } y_j^2 = 1, \end{cases}
     $$
     retains $P^{(s)} = P_1^{(s)}\cdots P_m^{(s)}$ inside the module, and outputs $V^{(s)} = V_1^{(s)}\cdots V_m^{(s)}$, which $\mathcal{P}$ sends to $\mathcal{V}$ over the public quantum channel. (As shown in Lemma 3.1, the alternate pair $\{|\Phi^-\rangle, |\Psi^+\rangle\}$ mentioned in `arXiv:2504.11552` is unitarily equivalent via local $Z$ on each $V_j$, so every result holds identically for both pairs.)
  3. $\mathcal{P}$ invokes HEPUF in $\mathtt{mode} = 2$: internally it measures each $P_j^{(s)}$ in basis $Z$ if $y_j^1 = 0$ or basis $X$ if $y_j^1 = 1$, returning classical outcomes $b^{(s)} = (b_1^{(s)}, \dots, b_m^{(s)}) \in \{0,1\}^m$, which $\mathcal{P}$ sends to $\mathcal{V}$ over the public classical channel.
  4. $\mathcal{V}$ measures each received qubit $\tilde{V}_j^{(s)}$ in basis $y_j^1$, obtains $a^{(s)} = (a_1^{(s)}, \dots, a_m^{(s)})$, and **accepts** iff $a_j^{(s)} \oplus \tilde{b}_j^{(s)} = y_j^2$ for all $j = 1, \dots, m$ (otherwise **rejects**).

### 1.2 Multi-Session Reuse Security Game and Metrics

We consider an **unbounded quantum network adversary** $\mathcal{A}$ (unrestricted quantum memory, arbitrary coherent multi-qubit quantum channels and measurements across sessions, operating on the enrolled challenge $x$ after setup) who observes or actively participates in $k$ accepted earlier sessions and $r$ rejected (or adversary-initiated) earlier sessions on the same challenge $x$, and then attempts to **impersonate** $\mathcal{P}$ to $\mathcal{V}$ in a final test session (session $k + r + 1$) without the honest prover $\mathcal{P}$ responding on that test session's quantum registers.

As in standard quantum-cryptographic reuse analysis, when $r = 0$ (strict **abort-on-first-rejection** policy, where $\mathcal{V}$ retires $x$ upon any failed session), we characterize both:
1. The **joint game-winning probability**
   $$
   P_{\mathrm{joint}}(k, m, \delta) := \Pr\big[\mathcal{V} \text{ accepts sessions } 1, \dots, k \;\wedge\; \mathcal{V} \text{ accepts } \mathcal{A} \text{ in session } k+1\big],
   $$
2. The **conditional impersonation probability** given that the earlier sessions pass with high probability $\Pr[\mathrm{acc}_{1..k}] \ge 1 - \eta$:
   $$
   P_{\mathrm{imp}\mid\mathrm{acc}}(k, m, \delta; \eta) := \Pr\big[\mathcal{V} \text{ accepts } \mathcal{A} \text{ in session } k+1 \;\big|\; \mathrm{acc}_{1..k}\big] \;\le\; \frac{P_{\mathrm{joint}}(k, m, \delta)}{1 - \eta}.
   $$
(Without a lower bound on $\Pr[\mathrm{acc}_{1..k}]$, an adversary can trivially condition on an exponentially rare $2^{-m}$ acceptance event while retaining an untouched stolen register to force $P_{\mathrm{imp}\mid\mathrm{acc}} = 1$; thus $P_{\mathrm{joint}}$ and Bayes' rule for $\Pr[\mathrm{acc}_{1..k}] \ge 1 - \eta$ are the exact rigorous security quantities.)

### 1.3 Master Classification of Challenge Reusability

Our theorems completely resolve both protocols across every combination of earlier session counts $(k, r)$, CPUF bias $\delta \in [0, 1/2)$, and hardware/channel assumptions:

| Regime | Protocol & Hardware / Channel Assumptions | Earlier Sessions $(k\text{ acc},\, r\text{ rej/fake-}\mathcal{V})$ | Exact Bound / Explicit Attack | Safe Reuse Verdict |
|---|---|---|---|---|
| **1A** | **Offline**, trusted ideal $|\Phi^+\rangle^{\otimes m}$ per session, session-bound allocation | Arbitrary $k, r \ge 0$ | **Exact:** $P_{\mathrm{imp}} = 2^{-m}$ (zero leakage of $y$; holds even if $y$ is public) | **YES — Unlimited reuse** (all $k, r, \delta$) |
| **1B** | **Offline**, pre-shared pool of $|\Phi^+\rangle^{\otimes m}$ + unauthenticated $\mathcal{V}\to\mathcal{P}$ trigger | $r = 1$ pre-query | **Exact attack:** $P_{\mathrm{imp}} = 1$ (pre-query desynchronization replay) | **NO** unless slots are session-authenticated / freshly allocated |
| **1C** | **Offline**, imperfect Bell pairs with **product** fidelity $F(\rho_{V_j P_j}, \Phi^+) \ge 1-\epsilon$ ($\epsilon < 1/2$), coherent purification $E$, session-bound | Arbitrary $k, r \ge 0$ | **Exact tight monogamy bound:** $P_{\mathrm{imp}} \le \big(\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}\big)^m$ (sharpens & fixes `2504.11552` Thm. 2) | **YES — Unlimited reuse** for all $\epsilon < 1/2$ |
| **1D** | **Offline**, imperfect Bell pairs with **correlated marginal** fidelity $F(\rho_{V_j P_j}, \Phi^+) \ge 1-\epsilon$ only | $r = 1$ rej (or $O(\log m)$ untrusted) | $k=0$: exp. small; $r=1$: **$P_{\mathrm{imp}} \ge \frac{4}{3}\epsilon$**; known $y$: **$P_{\mathrm{imp}} \ge 2\epsilon$** (non-negligible!) | **NO** exponential guarantee under reuse |
| **1E** | **Offline**, untrusted entanglement channel (no fidelity bound) | $r \ge 1$ rejected / fake-$\mathcal{V}$ | **Exact attack:** $P_{\mathrm{imp}} = 1$ (quantum memory); $P_{\mathrm{imp}} \ge 1 - m\cdot 2^{-(r+1)}$ (classical memory) | **NO** — broken in $r = 1$ session |
| **1F** | **Offline**, untrusted entanglement channel, **strict abort-on-reject** ($r=0$) | $k$ accepted, $r = 0$ | **Matching $\Theta(2^{-k})$ bounds:** $\big(\frac{2^k}{2^k+2-\sqrt{2}}\big)^m \le P_{\mathrm{joint}} \le \big(1 - \frac{1-2\delta}{(3+2\sqrt{2})(2^{k+1}-1)+1}\big)^m$ ($k \ge 1$) | **Bounded logarithmic reuse ONLY:** secure iff $k \le \log_2((1-2\delta)m) - \omega(1)$; broken at $k \ge \log_2 m + \omega(1)$ |
| **2A** | **Online HEPUF** verbatim (`2504.11552`, no quantum lock / unauthenticated $\mathcal{V}\to\mathcal{P}$ trigger, OR rejections allowed) | $r = 1$ rejected OR $1$ off-band query to $\mathcal{P}$ | **Exact attack:** $P_{\mathrm{imp}} = 1$ (verbatim replay of $(V^{(1)}, b^{(1)})$); classical learning in $r = O(\log m)$ | **NO** — broken in $1$ session unless abort-on-reject AND query lock hold |
| **2B** | **Online HEPUF**, purely passive classical eavesdropper (no quantum-channel access) | Arbitrary $k \ge 0$ | **Exact:** zero leakage from $b^{(s)}$; $P_{\mathrm{imp}} = \big(\frac{1}{2}+\delta\sqrt{\frac{1+4\delta^2}{2}}\big)^m$ | **YES — Unlimited reuse** against classical-only eavesdropper |
| **2C** | **Online HEPUF**, active quantum channel adversary, **abort-on-reject** ($r=0$) + **no off-band $\mathcal{P}$ queries**, verbatim **Order A** | $k$ accepted, $r = 0$ | **EXACT ZERO-GAP ($\delta=0$):** $P_{\mathrm{joint}} = \big(\frac{2k+1}{2k+2}\big)^m$; general $\delta$: $\big(1 - \frac{1}{2(k+1)}\big)^m \le P_{\mathrm{joint}} \le \big(1 - \frac{(1-2\delta)^2}{2(k+1)}\big)^m$ | **Bounded linear reuse ONLY:** secure iff $k = o((1-2\delta)^2 m)$; broken ($P_{\mathrm{joint}} \to 1$) at $k = \omega(m)$ |
| **2D** | **Online HEPUF**, modified with **receipt-before-$\mathtt{mode}=2$ barrier (Order B)** + abort-on-reject + no off-band queries + authenticated classical channel | $k$ accepted, $r = 0$ | **Matching $\Theta(1/k)$ bounds:** $\big(\frac{\lfloor (k-1)/2 \rfloor}{\lfloor (k-1)/2 \rfloor + 1}\big)^m \le P_{\mathrm{joint}} \le \big(1 - \frac{(1-2\delta)^2}{2(k+1)}\big)^m$ ($k \ge 3$) | **Bounded linear reuse ONLY:** sharp threshold remains $k = \Theta(m)$ |

---

## 2. Complete Analysis of Protocol 1 (Offline Bell-Pair Protocol)

### 2.1 Ideal Trusted Pre-Distributed Bell Pairs (Theorem 1A & Proposition 1B)

**Theorem 1A (Unlimited Reuse Under Ideal Session-Bound Bell Pairs).**
*Suppose that for every session $s \in \{1, \dots, k+r+1\}$, $\mathcal{V}$ and $\mathcal{P}$ share a fresh trusted state $|\Phi^+\rangle^{\otimes m}_{V^{(s)}P^{(s)}}$ decoupled from the adversary $\mathcal{A}$, and suppose session allocation is bound so that $\mathcal{A}$ cannot trigger $\mathcal{P}$ to measure $P^{(k+r+1)}$ before session $k+r+1$. Then for any $k, r \ge 0$, any mix of accepted and rejected earlier sessions, any active manipulation of the classical channel $\mathcal{P} \to \mathcal{V}$, and any CPUF bias $\delta \in [0, 1/2]$:*
1. *(Zero transcript leakage)* *The joint distribution of all earlier classical transcripts $(a^{(1)}, \dots, a^{(k+r)})$ and verifier verdicts $(\mathrm{ver}^{(1)}, \dots, \mathrm{ver}^{(k+r)})$ is strictly independent of $y = f(x)$.*
2. *(Exact impersonation bound)* *Even if $y = f(x)$ is revealed in full to an unbounded quantum adversary $\mathcal{A}$,*
   $$
   \Pr[\mathcal{V} \text{ accepts } \mathcal{A} \text{ in session } k+r+1] \;=\; 2^{-m}.
   $$

*Proof.*
For any session $s \le k+r$ and any coordinate $j \in \{1, \dots, m\}$, let $M_a^{(y_j)} := H^{y_j}|a\rangle\langle a|H^{y_j}$ be the basis-$y_j$ projector for $a \in \{0,1\}$. On $|\Phi^+\rangle_{V_j P_j}$,
$$
\Pr[a_j^{(s)} = a,\; b_j^{(s)} = b \mid y_j] = \Tr\big((M_b^{(y_j)} \otimes M_a^{(y_j)}) |\Phi^+\rangle\langle\Phi^+|\big) = \frac{1}{2}\,\delta_{a, b}
$$
for both $y_j = 0$ and $y_j = 1$ (since $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle+|11\rangle) = \frac{1}{\sqrt{2}}(|++\rangle+|--\rangle)$). Hence $a^{(s)} \sim \mathrm{Unif}(\{0,1\}^m)$ independently of $y$, and $b^{(s)} = a^{(s)}$ deterministically regardless of $y$. Therefore, for any adversarial strategy replacing $a^{(s)}$ by $\tilde{a}^{(s)} = a^{(s)} \oplus e^{(s)}$ (where $e^{(s)}$ may depend adaptively on $a^{(s)}$ and all prior history), $\mathcal{V}$'s acceptance bit is $\mathbf{1}[\tilde{a}^{(s)} = b^{(s)}] = \mathbf{1}[e^{(s)} = 0^m]$, which is strictly independent of $y$. By induction over sessions $1, \dots, k+r$, the entire earlier interaction reveals zero bits of information about $y$.

In the test session $t = k+r+1$, $\mathcal{V}$ holds the marginal $\rho_{V^{(t)}} = \Tr_{P^{(t)}}(|\Phi^+\rangle\langle\Phi^+|^{\otimes m}) = (I/2)^{\otimes m}$, completely decoupled from $\mathcal{A}$'s classical and quantum registers (including $y$). Consequently, for any basis string $y \in \{0,1\}^m$, $\mathcal{V}$'s measurement outcome $b^{(t)}$ is uniformly distributed on $\{0,1\}^m$ independently of $\mathcal{A}$'s string $\tilde{a}^{(t)}$, yielding $\Pr[\tilde{a}^{(t)} = b^{(t)}] = 2^{-m}$ exactly. $\square$

**Proposition 1B (Pre-Query Desynchronization Attack on Unauthenticated Pre-Shared Pools).**
*If $\mathcal{V}$ and $\mathcal{P}$ hold a pre-distributed offline pool of ideal $|\Phi^+\rangle^{\otimes m}$ pairs (as literally described in the offline setup of Protocol 1), and the classical challenge channel $\mathcal{V} \to \mathcal{P}$ is unauthenticated without session-bound Bell-pair indexing, then a single ($r = 1$) adversary-initiated query breaks Protocol 1 completely: $\Pr[\mathcal{V} \text{ accepts } \mathcal{A}] = 1$.*

*Proof.*
After observing challenge $x$ in an earlier session, $\mathcal{A}$ sends $x$ directly to $\mathcal{P}$ pretending to be $\mathcal{V}$, before $\mathcal{V}$ initiates the next session. $\mathcal{P}$ consumes the next unused batch of pre-shared Bell pairs shared with $\mathcal{V}$, measures its halves in basis $y = f(x)$, and transmits $a^* \in \{0,1\}^m$ publicly. When $\mathcal{V}$ later initiates session $k+1$ with the same challenge $x$ using that same unmeasured Bell-pair batch, $\mathcal{A}$ replies with $\tilde{a} = a^*$. Because $|\Phi^+\rangle^{\otimes m}$ gives $b = a^*$ deterministically in basis $y$, $\mathcal{V}$ accepts with probability $1$. Preventing this requires either authenticating $\mathcal{V}$'s session trigger or binding fresh entanglement allocation exclusively to verifier-initiated sessions. $\square$

---

### 2.2 Imperfect / Tampered Bell Pairs with Fidelity Guarantees (Theorem 1C & Proposition 1D)

We now analyze the imperfect-entanglement regime of `arXiv:2504.11552` Theorem 2 and show a sharp dichotomy between **product** per-pair fidelity and **correlated marginal** fidelity.

**Theorem 1C (Unlimited Reuse & Tight Monogamy Bound Under Product Per-Pair Fidelity).**
*Suppose in the test session $t = k+r+1$ (with session-bound fresh allocation), the $m$-pair state $\rho_{V^{(t)} P^{(t)} E}$ shared among $\mathcal{V}$, $\mathcal{P}$, and the adversary's entire register $E$ (which includes ALL quantum memories, classical transcripts, and verdicts from all $k+r$ earlier sessions, as well as possibly full knowledge of $y = f(x)$) has product marginal on $V^{(t)} P^{(t)}$:*
$$
\rho_{V^{(t)} P^{(t)}} = \bigotimes_{j=1}^m \rho_{V_j P_j}, \qquad F\big(\rho_{V_j P_j},\, |\Phi^+\rangle\langle\Phi^+|\big) := \langle\Phi^+|\rho_{V_j P_j}|\Phi^+\rangle \ge 1 - \epsilon \quad \forall j \in \{1, \dots, m\},
$$
*with $\epsilon \in [0, 1/2]$. Then for EVERY fixed $y \in \{0,1\}^m$, arbitrary $k, r \ge 0$, and arbitrary coherent quantum side information $E$:*
$$
\Pr\big[\mathcal{V} \text{ accepts } \mathcal{A} \text{ in session } t \;\big|\; Y = y\big] \;\le\; \left(\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}\right)^m.
$$
*Moreover, this bound is **exact and tight** for every $\epsilon \in [0, 1/2]$ and every $m \ge 1$.*

*Proof.*
Fix any $y = (y_1, \dots, y_m) \in \{0,1\}^m$. Let $B^m = (B_1, \dots, B_m)$ be $\mathcal{V}$'s measurement outcomes in bases $y_1, \dots, y_m$ ($Z$ if $y_j = 0$, $X$ if $y_j = 1$), and let $\bar{B}^m = (\bar{B}_1, \dots, \bar{B}_m)$ and $\bar{A}^m = (\bar{A}_1, \dots, \bar{A}_m)$ be the outcomes if $\mathcal{V}$ and $\mathcal{P}$ instead measured in the **complementary** bases $\bar{y}_j := 1 - y_j$. Because the complementary bases are mutually unbiased ($c = 1/2$ per qubit), the Tomamichel–Renner min/max entropic uncertainty relation for $m$ qubits (PRL 106, 110506 (2011)) yields
$$
H_{\min}(B^m \mid E) + H_{\max}(\bar{B}^m \mid P^m) \;\ge\; m.
$$
By the operational interpretation of conditional min-entropy (König–Renner–Schaffner 2009), $\mathcal{A}$'s optimal guessing probability for $B^m$ given $E$ (and fixed known $y$) is $P_{\mathrm{guess}}(B^m \mid E) = 2^{-H_{\min}(B^m \mid E)}$, hence
$$
P_{\mathrm{guess}}(B^m \mid E) \;\le\; 2^{-m} \cdot 2^{H_{\max}(\bar{B}^m \mid P^m)}.
$$
By data processing of $H_{\max}$ under $\mathcal{P}$'s local measurement $P^m \mapsto \bar{A}^m$, we have $H_{\max}(\bar{B}^m \mid P^m) \le H_{\max}(\bar{B}^m \mid \bar{A}^m)$. For classical random variables $(U, V)$, the exact closed-form conditional max-entropy is $2^{H_{\max}(U \mid V)} = \sum_v p(v)\big(\sum_u \sqrt{p(u \mid v)}\big)^2$. Because $\rho_{V^{(t)} P^{(t)}} = \bigotimes_{j=1}^m \rho_{V_j P_j}$ is a product state, the pairs $(\bar{B}_j, \bar{A}_j)$ are mutually independent across $j = 1, \dots, m$, so this classical expression factors exactly:
$$
2^{H_{\max}(\bar{B}^m \mid \bar{A}^m)} = \prod_{j=1}^m \left[\sum_{a \in \{0,1\}} p_j(a)\Big(\sqrt{1 - q_j(a)} + \sqrt{q_j(a)}\Big)^2\right],
$$
where $p_j(a) := \Pr[\bar{A}_j = a]$ and $q_j(a) := \Pr[\bar{B}_j \neq \bar{A}_j \mid \bar{A}_j = a]$. For each $j$, the mismatch probability in the complementary basis is
$$
\epsilon_j := \sum_{a \in \{0,1\}} p_j(a) q_j(a) = \Pr[\bar{B}_j \neq \bar{A}_j] = \begin{cases} \langle\Phi^-|\rho_{V_j P_j}|\Phi^-\rangle + \langle\Psi^-|\rho_{V_j P_j}|\Psi^-\rangle & (\bar{y}_j = 1), \\ \langle\Psi^+|\rho_{V_j P_j}|\Psi^+\rangle + \langle\Psi^-|\rho_{V_j P_j}|\Psi^-\rangle & (\bar{y}_j = 0), \end{cases}
$$
so in both cases $\epsilon_j \le 1 - \langle\Phi^+|\rho_{V_j P_j}|\Phi^+\rangle \le \epsilon \le 1/2$. Since $g(q) := (\sqrt{1-q} + \sqrt{q})^2 = 1 + 2\sqrt{q(1-q)}$ is concave on $[0, 1]$ and increasing on $[0, 1/2]$, Jensen's inequality gives
$$
\sum_{a \in \{0,1\}} p_j(a) g(q_j(a)) \;\le\; g(\epsilon_j) \;\le\; 1 + 2\sqrt{\epsilon(1-\epsilon)}.
$$
Multiplying over $j = 1, \dots, m$ yields
$$
P_{\mathrm{guess}}(B^m \mid E) \;\le\; 2^{-m}\big(1 + 2\sqrt{\epsilon(1-\epsilon)}\big)^m \;=\; \left(\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}\right)^m.
$$

*(Alternative elementary proof for $m = 1$.)* Let $M_0, M_1$ be $\mathcal{A}$'s guessing POVM on $E$, and set $A_y := M_0 - M_1$ (so $-I \le A_y \le I$). For $y = 0$, the Hermitian observables $O_1 := Z_V \otimes I_P \otimes A_0$ and $O_2 := X_V \otimes X_P \otimes I_E$ anticommute ($O_1 O_2 + O_2 O_1 = 0$) and satisfy $O_1^2 \le I$, $O_2^2 = I$. Therefore $(\cos\theta\, O_1 + \sin\theta\, O_2)^2 \le I$ for all $\theta$, implying $\langle O_1 \rangle^2 + \langle O_2 \rangle^2 \le 1$. Since $\langle O_2 \rangle = 2\Pr[X_V = X_P] - 1 \ge 1 - 2\epsilon$, we obtain $\langle O_1 \rangle \le 2\sqrt{\epsilon(1-\epsilon)}$ and hence $P_{\mathrm{guess}} = \frac{1 + \langle O_1 \rangle}{2} \le \frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}$. The $y = 1$ case swaps $Z \leftrightarrow X$.

*(Tightness.)* For any known $y \in \{0,1\}^m$, the product tripartite pure state
$$
|\Psi_{\mathrm{opt}}\rangle = \bigotimes_{j=1}^m \Big(\sqrt{1-\epsilon}\,|\Phi^+\rangle_{V_j P_j}|0\rangle_{E_j} + \sqrt{\epsilon}\,(Z_{V_j}^{1-y_j} X_{V_j}^{y_j}|\Phi^+\rangle_{V_j P_j})|1\rangle_{E_j}\Big)
$$
has $F(\rho_{V_j P_j}, \Phi^+) = 1 - \epsilon$ on every pair $j$, and conditional on $B_j = 0$ vs $B_j = 1$ produces pure states $\sqrt{1-\epsilon}|0\rangle \pm \sqrt{\epsilon}|1\rangle$ on $E_j$ with inner product $1 - 2\epsilon$, whose Helstrom optimal guessing probability is exactly $\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}$ per bit and $\big(\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}\big)^m$ jointly. $\square$

*Remark (Improvement over Theorem 2 of `arXiv:2504.11552`).* Theorem 2 of `arXiv:2504.11552` applied Winter's von Neumann conditional-entropy continuity bound to $H_{\max}$, obtaining $2^{-m(1 - 2\sqrt{\epsilon} - h_2(2\sqrt{\epsilon}))}$, which becomes trivial ($\ge 1$) already at $\epsilon \approx 0.031$. Theorem 1C rigorously closes that proof step, removes the continuity loss, and remains exponentially small across the entire physical range $0 \le \epsilon < 1/2$.

**Proposition 1D (Failure of Exponential Security Under Correlated Marginal Fidelity).**
*Suppose the channel guarantees only that each marginal pair in session $t$ satisfies $F(\rho_{V_j P_j}^{(t)}, |\Phi^+\rangle\langle\Phi^+|) \ge 1 - \epsilon$, without enforcing product structure across $j = 1, \dots, m$.*
1. *At $k = r = 0$ (single use, no reuse), impersonation remains exponentially small in $m$: even on any adversarially corrupted branch of probability $p$, predicting $\mathcal{V}$'s $m$ outcomes without knowing $y$ succeeds with probability at most $\big(\frac{1}{2} + \frac{1}{2}\sqrt{\frac{1}{2} + 2\delta^2}\big)^m$.*
2. *Once $x$ is reused, exponential decay in $m$ fails completely:*
   - *After $r = 1$ rejected (untrusted) session in which $\mathcal{A}$ extracts $E_j = H^{y_j}|a_j^{(1)}\rangle$ (Theorem 1E below), $\mathcal{A}$ prepares the correlated mixture $\rho^{(t)} = (1 - \frac{4}{3}\epsilon)|\Phi^+\rangle\langle\Phi^+|^{\otimes m} \otimes |0\rangle\langle 0|_C + \frac{4}{3}\epsilon \big(\bigotimes_{j=1}^m E_j \otimes \frac{I}{2}_{P_j}\big) \otimes |1\rangle\langle 1|_C$. Every marginal pair $j$ has fidelity $(1 - \frac{4}{3}\epsilon)\cdot 1 + \frac{4}{3}\epsilon \cdot \frac{1}{4} = 1 - \epsilon$, yet whenever flag $C = 1$ $\mathcal{A}$ replays $a^{(1)}$ and passes all $m$ bits with probability $1$, achieving $P_{\mathrm{imp}} \ge \frac{4}{3}\epsilon$ independent of $m$.*
   - *Once $y$ is learned (e.g., via $O(\log m)$ untrusted sessions), $\mathcal{A}$ mixes $(1 - 2\epsilon)|\Phi^+\rangle\langle\Phi^+|^{\otimes m}$ with $2\epsilon \bigotimes_{j=1}^m (H^{y_j}|0\rangle\langle 0|H^{y_j})_{V_j} \otimes (H^{y_j}|0\rangle\langle 0|H^{y_j})_{P_j}$. Every marginal pair has fidelity $(1 - 2\epsilon)\cdot 1 + 2\epsilon\cdot \frac{1}{2} = 1 - \epsilon$, and sending $\tilde{a} = 0^m$ on the corrupted branch achieves $P_{\mathrm{imp}} \ge 2\epsilon$ independent of $m$.* $\square$

---

### 2.3 Completely Untrusted Entanglement Channel (Theorems 1E & 1F)

Now suppose $\mathcal{A}$ fully controls the entanglement distribution channel in every session (no fidelity enforcement).

**Theorem 1E (Single-Session Break Under Rejected / Fake-Verifier Sessions).**
*In Protocol 1 with an untrusted entanglement distribution channel:*
1. *(Exact $r = 1$ quantum-memory break)* *With $r = 1$ rejected session (or $1$ adversary-initiated query to $\mathcal{P}$), an adversary with $m$ qubits of quantum memory achieves $P_{\mathrm{imp}} = 1$ in the next session.*
2. *(Memoryless classical break)* *Without quantum memory, after $r$ rejected (or fake-$\mathcal{V}$) sessions, an adversary achieves $P_{\mathrm{imp}} \ge 1 - m\cdot 2^{-(r+1)}$.*

*Proof.*
(1) In session 1, $\mathcal{A}$ prepares $m$ local Bell pairs $|\Phi^+\rangle_{E_j P_j}$, sends $P_j$ to $\mathcal{P}$, keeps $E_j$ in quantum memory, and sends dummy qubits to $\mathcal{V}$. When $\mathcal{P}$ measures $P_j$ in basis $y_j$ and announces $a_j^{(1)}$, $\mathcal{A}$'s qubit $E_j$ collapses to the exact pure eigenstate $H^{y_j}|a_j^{(1)}\rangle$. In session 2, $\mathcal{A}$ sends $E_1, \dots, E_m$ to $\mathcal{V}$ as $\mathcal{V}$'s "Bell-pair halves" and sends $\tilde{a}^{(2)} = a^{(1)}$. $\mathcal{V}$ measures $E_j$ in basis $y_j$, obtains $b_j^{(2)} = a_j^{(1)}$ deterministically for every $j$, and accepts with probability $1$.

(2) Without quantum memory, in each of $r$ sessions $\mathcal{A}$ sends $|0\rangle^{\otimes m}$ to $\mathcal{P}$. For each coordinate $j$, if $y_j = 0$ then $a_j^{(1)} = \cdots = a_j^{(r)} = 0$ deterministically; if $y_j = 1$ then $a_j^{(s)}$ is i.i.d. uniform, so all $r$ bits equal $0$ with probability $2^{-r}$. Setting $\hat{y}_j = 0$ iff $a_j^{(1)} = \cdots = a_j^{(r)} = 0$ yields bit error probability $\frac{1}{2} 2^{-r} = 2^{-(r+1)}$ (at $\delta = 0$, and at most $2^{-(r+1)}$ for $\delta \ge 0$), so by a union bound $\hat{y} = y$ with probability at least $1 - m\cdot 2^{-(r+1)}$, after which sending $\bigotimes_j H^{\hat{y}_j}|0\rangle$ and $\tilde{a} = 0^m$ passes with probability $1$. $\square$

We now turn to the **all-accepted** regime ($r = 0$, strict abort-on-first-rejection) under an untrusted entanglement channel, where we establish a **sharp logarithmic reuse threshold $k = \Theta(\log m)$**.

**Theorem 1F (Sharp Logarithmic Reuse Threshold for Protocol 1 Under Untrusted Entanglement and All-Accepted Sessions).**
*Consider Protocol 1 with an untrusted entanglement distribution channel, strict abort-on-rejection ($r = 0$), $k \ge 0$ earlier accepted sessions reusing challenge $x$, $m \ge 1$ bits, and CPUF bias $\delta \in [0, 1/2)$.*
1. *(Baseline $k = 0$)* *The exact optimal impersonation probability with no earlier sessions is*
   $$
   P_{\mathrm{joint}}^{\mathrm{off,untr}}(0, m, \delta) \;=\; \left(\frac{1}{2} + \frac{1}{2}\sqrt{\frac{1}{2} + 2\delta^2}\right)^m \qquad \Big(= \cos^{2m}\!\frac{\pi}{8} \text{ at } \delta = 0\Big).
   $$
2. *(Explicit Lower Bound — Zero-Rejection Exponential Amplifier)* *For every $k \ge 1$, every $m \ge 1$, and every $\delta \in [0, 1/2]$, there exists an explicit causal quantum attack (using $3$-dimensional memory per coordinate) that passes all $k$ earlier sessions AND impersonates session $k+1$ with probability*
   $$
   P_{\mathrm{joint}}^{\mathrm{off,untr}}(k, m, \delta) \;\ge\; \left(\frac{2^k}{2^k + 2 - \sqrt{2}}\right)^m \;=\; \left(1 - \frac{2 - \sqrt{2}}{2^k + 2 - \sqrt{2}}\right)^m.
   $$
   *(An orthogonal-learning variant recovers $y = f(x)$ with zero error in session $k$ and achieves $\big(\frac{2^{k-1}}{2^{k-1} + 1}\big)^m$ for all $k \ge 1$.)*
3. *(Matching $\Theta(2^{-k})$ Upper Bound Against All Coherent $m$-Bit Adversaries)* *For every $k \ge 0$, every $m \ge 1$, every $\delta \in [0, 1/2)$, and every unbounded coherent multi-qubit causal quantum adversary $\mathcal{A}$,*
   $$
   P_{\mathrm{joint}}^{\mathrm{off,untr}}(k, m, \delta) \;\le\; \left(1 - \frac{1 - 2\delta}{(3 + 2\sqrt{2})(2^{k+1} - 1) + 1}\right)^m.
   $$
   *Consequently, under an untrusted entanglement channel with strict abort-on-reject, challenge reuse maintains exponential security if and only if $k \le \log_2((1-2\delta)m) - \omega(1)$, and is completely broken ($P_{\mathrm{joint}} \to 1$) once $k \ge \log_2 m + \omega(1)$.*

*Proof.*
**Part 1 ($k = 0$).** For a single bit $y \in \{0,1\}$, sending $\tilde{a} = 1$ with state $\rho_V$ is equivalent to sending $\tilde{a} = 0$ with $Y\rho_V Y$, so WLOG $\tilde{a} = 0$. The verifier acceptance probability is $\Tr\big((p_0 |0\rangle\langle 0| + p_1 |+\rangle\langle +|)\rho_V\big) \le \lambda_{\max}(p_0|0\rangle\langle 0| + p_1|+\rangle\langle +|) = \frac{1}{2} + \frac{1}{2}\sqrt{p_0^2 + p_1^2} = \frac{1}{2} + \frac{1}{2}\sqrt{\frac{1}{2} + 2\delta^2}$. Because $p_0|0\rangle\langle 0| + p_1|+\rangle\langle +| \ge 0$, its $m$-fold tensor power has maximum eigenvalue $\big(\lambda_{\max}\big)^m$, giving exact equality for all $m \ge 1$.

**Part 2 (Zero-Rejection Exponential Amplifier, $k \ge 1$).** We construct the attack independently on each coordinate $j \in \{1, \dots, m\}$, achieving the exact same probability for $y_j = 0$ and $y_j = 1$ (hence independent of $\delta$). Let $c := 1 - \frac{1}{\sqrt{2}}$ and set
$$
\epsilon := \frac{c}{2^{k-1} + c} \in \Big(0, \frac{1}{2}\Big), \qquad \text{so } 1 - \epsilon = \frac{2^k}{2^k + 2 - \sqrt{2}} \quad \text{and} \quad 2^{k-1}\frac{\epsilon}{1 - \epsilon} = c = 1 - \frac{1}{\sqrt{2}}.
$$
- *Session 1 (sole nonzero-rejection step):* $\mathcal{A}$ prepares the unit state on $V_1 P_1 M_1$ ($\dim M_1 = 3$):
  $$
  |\Psi_1\rangle = \sqrt{1 - 2\epsilon}\,|\Phi^+\rangle|0\rangle_M + \sqrt{\epsilon}\,|\Phi^-\rangle|1\rangle_M + \sqrt{\epsilon}\,|\Psi^+\rangle|2\rangle_M,
  $$
  distributes $(V_1, P_1)$, observes $\mathcal{P}$'s announcement $a_1 \in \{0,1\}$, forwards $\tilde{a}_1 = a_1$ to $\mathcal{V}$, and applies the conditional phase gate $\mathrm{diag}(1, (-1)^{a_1}, (-1)^{a_1})$ to $M_1$.
  - If $y = 0$ ($Z$-basis): $|\Phi^+\rangle$ and $|\Phi^-\rangle$ satisfy $b_1 = a_1$ with probability $1$, while $|\Psi^+\rangle$ gives $b_1 \neq a_1$ (rejected with probability $\epsilon$). For **both** $a_1 = 0$ and $a_1 = 1$, after the conditional phase gate the normalized post-acceptance state of $M_1$ is identically $|m_1(0)\rangle = \sqrt{1 - \beta_1^2}|0\rangle + \beta_1|1\rangle$, where $\beta_1^2 := \frac{\epsilon}{1-\epsilon}$.
  - If $y = 1$ ($X$-basis): $|\Phi^+\rangle$ and $|\Psi^+\rangle$ accept while $|\Phi^-\rangle$ rejects (probability $\epsilon$). For both $a_1 \in \{0,1\}$, the normalized post-acceptance state of $M_1$ is identically $|m_1(1)\rangle = \sqrt{1 - \beta_1^2}|0\rangle + \beta_1|2\rangle$.
  Thus Session 1 is accepted with probability $1 - \epsilon$ for both $y \in \{0,1\}$, leaving overlap $\langle m_1(0)|m_1(1)\rangle = 1 - \beta_1^2$.
- *Sessions $s = 2, \dots, k$ (zero rejection probability, doubling $1 - F$ at every session):* Inductively, at the start of session $s$ the normalized memory states are $|m_{s-1}(0)\rangle = \sqrt{1 - \beta_{s-1}^2}|0\rangle + \beta_{s-1}|1\rangle$ and $|m_{s-1}(1)\rangle = \sqrt{1 - \beta_{s-1}^2}|0\rangle + \beta_{s-1}|2\rangle$ with $\beta_{s-1}^2 = 2^{s-2}\frac{\epsilon}{1-\epsilon} \le \frac{1}{2}$. $\mathcal{A}$ applies the fixed isometry $W : \mathbb{C}^3_M \to \mathcal{H}_{V_s P_s} \otimes \mathbb{C}^2_{M'}$ defined by
  $$
  W|0\rangle = |\Phi^+\rangle|0\rangle, \qquad W|1\rangle = |\Phi^-\rangle|1\rangle, \qquad W|2\rangle = -|\Psi^+\rangle|1\rangle.
  $$
  Because $|\Phi^+\rangle, |\Phi^-\rangle, |\Psi^+\rangle$ are mutually orthogonal, $W^\dagger W = I_3$. Distributing $(V_s, P_s)$ and forwarding $\tilde{a}_s = a_s$:
  - If $y = 0$: $W|m_{s-1}(0)\rangle$ is supported solely on $\{|\Phi^+\rangle, |\Phi^-\rangle\}$, so $\mathcal{V}$ accepts with **probability $1$** (zero rejection!). Applying $Z^{a_s}$ to $M'$ yields $|\psi_s(0)\rangle = \sqrt{1-\beta_{s-1}^2}|0\rangle + \beta_{s-1}|1\rangle$ for both $a_s \in \{0,1\}$.
  - If $y = 1$: $W|m_{s-1}(1)\rangle$ is supported solely on $\{|\Phi^+\rangle, |\Psi^+\rangle\}$, so $\mathcal{V}$ accepts with **probability $1$** (zero rejection!). Applying $Z^{a_s}$ to $M'$ yields $|\psi_s(1)\rangle = \sqrt{1-\beta_{s-1}^2}|0\rangle - \beta_{s-1}|1\rangle$ for both $a_s \in \{0,1\}$.
  Notice that the inner product drops from $1 - \beta_{s-1}^2$ to
  $$
  \langle \psi_s(0) | \psi_s(1) \rangle = (1 - \beta_{s-1}^2) - \beta_{s-1}^2 = 1 - 2\beta_{s-1}^2 = 1 - \beta_s^2, \qquad \beta_s^2 := 2\beta_{s-1}^2 = 2^{s-1}\frac{\epsilon}{1-\epsilon}.
  $$
  If $s < k$, since the unit vectors $\{|\psi_s(0)\rangle, |\psi_s(1)\rangle\} \subset \mathbb{C}^2$ and the target unit vectors $\{|m_s(0)\rangle, |m_s(1)\rangle\} \subset \mathbb{C}^3$ have the exact same Gram matrix $\begin{pmatrix}1 & 1-\beta_s^2\\ 1-\beta_s^2 & 1\end{pmatrix}$, there exists an exact isometry $U_s : \mathbb{C}^2 \to \mathbb{C}^3$ mapping $|\psi_s(y)\rangle \mapsto |m_s(y)\rangle$, completing the induction.
- *Session $k+1$ (zero-error impersonation):* After session $k$, the two unit memory states have inner product $1 - \beta_k^2 = 1 - 2^{k-1}\frac{\epsilon}{1-\epsilon} = \frac{1}{\sqrt{2}} = \langle 0 | + \rangle$ (for $k = 1$, $|m_1(0)\rangle, |m_1(1)\rangle$ already have inner product $\frac{1}{\sqrt{2}}$). Hence there exists an exact isometry $U_{\mathrm{out}}$ mapping $|\psi_k(0)\rangle \mapsto |0\rangle$ and $|\psi_k(1)\rangle \mapsto |+\rangle$. Sending the resulting qubit $V_{k+1}$ to $\mathcal{V}$ along with $\tilde{a}_{k+1} = 0$ passes $\mathcal{V}$'s verification with probability $1$ for both $y = 0$ and $y = 1$. Multiplying across all $m$ coordinates gives exact joint probability $(1 - \epsilon)^m = \big(\frac{2^k}{2^k + 2 - \sqrt{2}}\big)^m$. (Replacing $c = 1 - \frac{1}{\sqrt{2}}$ with $c = 1$ gives $\langle\psi_k(0)|\psi_k(1)\rangle = 0$, allowing projective recovery of $y$ with zero error and joint probability $\big(\frac{2^{k-1}}{2^{k-1}+1}\big)^m$.)

**Part 3 (Matching $\Theta(2^{-k})$ Upper Bound).** We first prove the single-bit unbiased ($\delta = 0$) upper bound and then lift simultaneously to all $m$ bits and arbitrary bias $\delta \in [0, 1/2)$ via parallel repetition of quantum combs.

*Step 3a (Single-bit unbiased upper bound, $m = 1$, $\delta = 0$).* Consider any causal quantum strategy for $y \in \{0,1\}$ with equal prior $1/2$. In session $s \in \{1, \dots, k\}$, after classical transcript $\tau$ from sessions $1, \dots, s-1$, the adversary's classical response rule $a_s \mapsto \tilde{a}_s$ is a (possibly randomized) choice among the four deterministic Boolean functions $f_s \in \{\mathrm{eq}, \mathrm{neq}, \mathrm{c0}, \mathrm{c1}\}$ defined by $\mathrm{eq}(a) = a$, $\mathrm{neq}(a) = 1-a$, $\mathrm{c0}(a) = 0$, $\mathrm{c1}(a) = 1$. Sampling $f_s$ prior to preparing $(V_s, P_s)$ (without loss of generality, by convexity/purification of classical randomness) and purifying the adversary's operations to isometries $W_{s, \tau, f_s}$, for every classical transcript $\tau$ the unnormalized post-acceptance memory states $|m_s(0, \tau)\rangle$ and $|m_s(1, \tau)\rangle$ remain **pure**. Define the survival probability $S_s := \frac{1}{2}\sum_\tau (\|m_s(0,\tau)\|^2 + \|m_s(1,\tau)\|^2)$, session-$s$ rejection probability $Q_s := S_{s-1} - S_s$, and transcript-averaged Bures distance $B_s \ge 0$ by
$$
B_s^2 := \sum_{\tau} B^2(|m_s(0,\tau)\rangle, |m_s(1,\tau)\rangle), \qquad 2 B^2(|u\rangle, |v\rangle) := \|u\|^2 + \|v\|^2 - 2|\langle u | v \rangle| = \min_{\phi \in [0, 2\pi)} \big\| |u\rangle - e^{i\phi}|v\rangle \big\|^2.
$$
Initially $S_0 = 1$ and $B_0 = 0$. Fix any $(\tau, f_s)$ at step $s$, and absorb the optimal phase $e^{i\phi^*}$ into $|m_{s-1}(1, \tau)\rangle$ so that $\|m_{s-1}(0,\tau) - m_{s-1}(1,\tau)\| = \sqrt{2}\,B_{s-1,\tau,f_s}$. We bound the single-branch increment $B_{s,\tau,f_s}$ in each case:

- *Case $f_s = \mathrm{eq}$ (and symmetrically $f_s = \mathrm{neq}$ via $|\Phi^+\rangle \leftrightarrow |\Psi^-\rangle, |\Phi^-\rangle \leftrightarrow |\Psi^+\rangle$):* Expand $W_{s,\tau,f_s}|m_{s-1}(y,\tau)\rangle = |\Phi^+\rangle|u_y\rangle + |\Phi^-\rangle|a_y\rangle + |\Psi^+\rangle|b_y\rangle + |\Psi^-\rangle|c_y\rangle$. Then $q_0 = \|b_0\|^2 + \|c_0\|^2$, $q_1 = \|a_1\|^2 + \|c_1\|^2$, $Q_{s,\tau,f_s} = \frac{1}{2}(q_0 + q_1)$, and for $a \in \{0,1\}$ the post-acceptance vectors are $|m_s(0, \tau, a)\rangle = \frac{1}{\sqrt{2}}(|u_0\rangle + (-1)^a|a_0\rangle)$ and $|m_s(1, \tau, a)\rangle = \frac{1}{\sqrt{2}}(|u_1\rangle + (-1)^a|b_1\rangle)$. Choosing zero relative phase on both $a = 0, 1$ upper-bounds $2 B_{s,\tau,f_s}^2$:
  $$
  2 B_{s,\tau,f_s}^2 \;\le\; \sum_{a \in \{0,1\}} \left\|\frac{u_0 - u_1}{\sqrt{2}} + \frac{(-1)^a(a_0 - b_1)}{\sqrt{2}}\right\|^2 \;=\; \|u_0 - u_1\|^2 + \|a_0 - b_1\|^2.
  $$
  Using the identity $a_0 - b_1 = (a_0 - a_1) - (b_1 - b_0) + (a_1 - b_0)$, the triangle inequality, $\|x - y\|^2 \le 2(\|x\|^2 + \|y\|^2)$, and $\|a_1 - b_0\| \le \|a_1\| + \|b_0\| \le \sqrt{2(q_0 + q_1)} = 2\sqrt{Q_{s,\tau,f_s}}$:
  $$
  \sqrt{2}\, B_{s,\tau,f_s} \;\le\; \sqrt{\|u_0 - u_1\|^2 + 2(\|a_0 - a_1\|^2 + \|b_0 - b_1\|^2)} + \|a_1 - b_0\| \;\le\; \sqrt{2}\cdot (\sqrt{2}\,B_{s-1,\tau,f_s}) + 2\sqrt{Q_{s,\tau,f_s}},
  $$
  so $B_{s,\tau,f_s} \le \sqrt{2}\,B_{s-1,\tau,f_s} + \sqrt{2}\sqrt{Q_{s,\tau,f_s}}$.

- *Case $f_s = \mathrm{c0}$ (and symmetrically $f_s = \mathrm{c1}$ via Pauli $Y$ on $V_s$):* Write $W|m_{s-1}(0)\rangle = |0\rangle_{V_s}|\alpha_0\rangle + |1\rangle_{V_s}|\beta_0\rangle$ and $W|m_{s-1}(1)\rangle = |+\rangle_{V_s}|\alpha_1\rangle + |-\rangle_{V_s}|\beta_1\rangle$, so $Q_{s,\tau,f_s} = \frac{1}{2}(\|\beta_0\|^2 + \|\beta_1\|^2)$ and $S_{\mathrm{cur}} = \frac{1}{2}(\|\alpha_0\|^2 + \|\alpha_1\|^2)$. Expand $|\alpha_0\rangle = |0\rangle_{P_s}|u_0\rangle + |1\rangle_{P_s}|v_0\rangle$ and $|\alpha_1\rangle = |+\rangle_{P_s}|u_1\rangle + |-\rangle_{P_s}|v_1\rangle$; after $\mathcal{P}$ measures $P_s$, the post-acceptance fidelity is $F_{\mathrm{cur}} = |\langle u_0 | u_1 \rangle| + |\langle v_0 | v_1 \rangle|$. Meanwhile,
  $$
  \frac{1}{\sqrt{2}}|\langle \alpha_0 | \alpha_1 \rangle| = \frac{1}{2}\big|\langle u_0|u_1\rangle + \langle u_0|v_1\rangle + \langle v_0|u_1\rangle - \langle v_0|v_1\rangle\big| \le \frac{F_{\mathrm{cur}} + \|u_0\|\|v_1\| + \|v_0\|\|u_1\|}{2} \le \frac{F_{\mathrm{cur}} + S_{\mathrm{cur}}}{2}.
  $$
  Define $B_\alpha \ge 0$ by $B_\alpha^2 := S_{\mathrm{cur}} - \frac{1}{\sqrt{2}}|\langle \alpha_0 | \alpha_1 \rangle|$. Subtracting the inequality above from $S_{\mathrm{cur}}$ gives $B_\alpha^2 \ge \frac{1}{2}(S_{\mathrm{cur}} - F_{\mathrm{cur}}) = \frac{1}{2} B_{s,\tau,f_s}^2$, i.e., $B_{s,\tau,f_s} \le \sqrt{2}\, B_\alpha$. On the other hand, since $2 B_\alpha^2 = \min_\phi \||0\rangle|\alpha_0\rangle - e^{i\phi}|+\rangle|\alpha_1\rangle\|^2$, the triangle inequality gives
  $$
  \sqrt{2}\,B_\alpha \;\le\; \big\| |0\rangle|\alpha_0\rangle - |+\rangle|\alpha_1\rangle \big\| \;\le\; \sqrt{2}\,B_{s-1,\tau,f_s} + \big\| |1\rangle|\beta_0\rangle - |-\rangle|\beta_1\rangle \big\|.
  $$
  Since $\langle 1 | - \rangle = -\frac{1}{\sqrt{2}}$, we have $\||1\rangle|\beta_0\rangle - |-\rangle|\beta_1\rangle\|^2 = \|\beta_0\|^2 + \|\beta_1\|^2 + \sqrt{2}\operatorname{Re}\langle \beta_0|\beta_1\rangle \le \big(1 + \frac{1}{\sqrt{2}}\big)(\|\beta_0\|^2 + \|\beta_1\|^2) = (2 + \sqrt{2})\,Q_{s,\tau,f_s}$. Combining $B_{s,\tau,f_s} \le \sqrt{2}\,B_\alpha$ yields $B_{s,\tau,f_s} \le \sqrt{2}\,B_{s-1,\tau,f_s} + \sqrt{2+\sqrt{2}}\sqrt{Q_{s,\tau,f_s}}$.

Since $\sqrt{2} < \sqrt{2+\sqrt{2}}$, every $(\tau, f_s)$ satisfies $B_{s,\tau,f_s} \le \sqrt{2}\,B_{s-1,\tau,f_s} + \sqrt{2+\sqrt{2}}\sqrt{Q_{s,\tau,f_s}}$. Summing squares over all $(\tau, f_s)$ and applying Minkowski's inequality yields
$$
B_s \;\le\; \sqrt{2}\, B_{s-1} + \sqrt{2+\sqrt{2}}\,\sqrt{Q_s} \qquad (s = 1, \dots, k).
$$
Unrolling from $B_0 = 0$ gives $B_k \le \sqrt{2+\sqrt{2}}\sum_{s=1}^k 2^{(k-s)/2}\sqrt{Q_s}$.

In the final session $k+1$ (WLOG $\tilde{a}_{k+1} = 0$ on each transcript $\tau$), write $V_{k+1,\tau}|m_k(0,\tau)\rangle = |0\rangle|w_{0,\tau}\rangle + |1\rangle|f_{0,\tau}\rangle$ and $V_{k+1,\tau}|m_k(1,\tau)\rangle = |+\rangle|w_{1,\tau}\rangle + |-\rangle|f_{1,\tau}\rangle$, with $P_{\mathrm{win}} = \frac{1}{2}\sum_\tau(\|w_{0,\tau}\|^2 + \|w_{1,\tau}\|^2)$ and $Q_{k+1} = S_k - P_{\mathrm{win}} = \frac{1}{2}\sum_\tau(\|f_{0,\tau}\|^2 + \|f_{1,\tau}\|^2)$. For every $\tau$,
$$
\sqrt{2 - \sqrt{2}}\,\sqrt{P_{\mathrm{win},\tau}} \;\le\; \big\| |0\rangle|w_{0,\tau}\rangle - |+\rangle|w_{1,\tau}\rangle \big\| \;\le\; \sqrt{2}\,B_{k,\tau} + \sqrt{2+\sqrt{2}}\,\sqrt{Q_{k+1,\tau}},
$$
and Minkowski's inequality over $\tau$ yields
$$
\sqrt{2 - \sqrt{2}}\,\sqrt{P_{\mathrm{win}}} \;\le\; \sqrt{2}\,B_k + \sqrt{2+\sqrt{2}}\,\sqrt{Q_{k+1}} \;\le\; \sqrt{2+\sqrt{2}}\left(\sum_{s=1}^k 2^{(k-s+1)/2}\sqrt{Q_s} + \sqrt{Q_{k+1}}\right).
$$
Squaring and applying Cauchy–Schwarz with $\sum_{s=1}^{k+1} Q_s = 1 - P_{\mathrm{win}}$ and $\sum_{s=1}^k 2^{k-s+1} + 1 = 2^{k+1} - 1$:
$$
(2 - \sqrt{2})\,P_{\mathrm{win}} \;\le\; (2 + \sqrt{2})(2^{k+1} - 1)(1 - P_{\mathrm{win}}).
$$
Since $\frac{2+\sqrt{2}}{2-\sqrt{2}} = 3 + 2\sqrt{2}$, solving for $P_{\mathrm{win}}$ gives the exact unbiased single-bit bound
$$
P_{\mathrm{win}} \;\le\; \mu_k := 1 - \frac{1}{(3 + 2\sqrt{2})(2^{k+1} - 1) + 1}.
$$
(At $k = 0$, $\mu_0 = 1 - \frac{1}{4 + 2\sqrt{2}} = \frac{1}{2} + \frac{1}{2\sqrt{2}} = \cos^2(\pi/8)$, matching Part 1 exactly!)

*Step 3b (Lift to $m$ bits and arbitrary bias $\delta \in [0, 1/2)$ via quantum-comb duality).* For one bit, the adversary's causal strategy is a finite-dimensional quantum comb $C \ge 0$ with output registers $(V_1 P_1), \tilde{A}_1, \dots, (V_k P_k), \tilde{A}_k, (V_{k+1}\tilde{A}_{k+1})$ and classical input registers $A_1, \dots, A_k$, tested against the PSD tester $T^{(k)}(\delta) = (1-2\delta)T^{(k)}(0) + 2\delta\, T^{(k)}_{y=0}$, where
$$
T^{(k)}_{y} = \left(\bigotimes_{s=1}^k \sum_{a_s,\tilde{a}_s \in \{0,1\}} |\tilde{a}_s\rangle\langle\tilde{a}_s|_{V_s}^{(y)} \otimes |a_s\rangle\langle a_s|_{P_s}^{(y)} \otimes |a_s\rangle\langle a_s|_{A_s} \otimes |\tilde{a}_s\rangle\langle\tilde{a}_s|_{\tilde{A}_s}\right) \otimes \sum_{\tilde{a}_{k+1}} |\tilde{a}_{k+1}\rangle\langle\tilde{a}_{k+1}|_{V_{k+1}}^{(y)} \otimes |\tilde{a}_{k+1}\rangle\langle\tilde{a}_{k+1}|_{\tilde{A}_{k+1}}.
$$
The comb SDP satisfies Slater's condition strictly (primal: maximally mixed comb; dual: large positive scalar multiples of identity). By strong SDP duality, there exist PSD dual comb certificates $Z^{(0)}$ for $T^{(k)}(0)$ with root scalar $z_0^{(0)} \le \mu_k$, and $Z^{(y=0)}$ for $T^{(k)}_{y=0}$ with root scalar $z_0^{(y=0)} = 1$. Their convex combination $Z(\delta) := (1-2\delta)Z^{(0)} + 2\delta\,Z^{(y=0)}$ is a valid PSD dual comb for $T^{(k)}(\delta)$ with root scalar
$$
z_0(\delta) = (1 - 2\delta)\mu_k + 2\delta \cdot 1 = 1 - \frac{1 - 2\delta}{(3 + 2\sqrt{2})(2^{k+1} - 1) + 1}.
$$
Because every dual comb constraint is a PSD linear operator inequality $P \otimes I \ge Q \ge 0$ or $z_0 I \ge Q \ge 0$, and $P \ge Q \ge 0 \implies P^{\otimes m} \ge Q^{\otimes m}$, taking the $m$-fold tensor power $Z(\delta)^{\otimes m}$ yields a valid dual comb certificate for the $m$-bit tester $(T^{(k)}(\delta))^{\otimes m}$ with root scalar $z_0(\delta)^m$. Hence every coherent $m$-bit causal quantum adversary satisfies $P_{\mathrm{joint}}^{\mathrm{off,untr}}(k, m, \delta) \le z_0(\delta)^m$. $\square$

---

## 3. Complete Analysis of Protocol 2 (Online HEPUF Protocol)

### 3.1 Exact Reduction to Reused BB84 States (Lemma 3.1)

**Lemma 3.1 (HEPUF Collapse and Pauli-$Y$ Reduction).**
*In Protocol 2 with $S = \{|\Phi^+\rangle, |\Psi^-\rangle\}$:*
1. *In every session $s$ and coordinate $j$, $\mathcal{P}$'s $\mathtt{mode} = 2$ outcome $b_j^{(s)} \in \{0,1\}$ is uniformly random ($\Pr[b_j^{(s)} = 0] = \Pr[b_j^{(s)} = 1] = \frac{1}{2}$) independently of $(y_j^1, y_j^2)$, and conditioned on $b_j^{(s)}$ the register $V_j^{(s)}$ collapses to the exact pure BB84 state*
   $$
   |\psi(y_j^1, y_j^2 \oplus b_j^{(s)})\rangle := H^{y_j^1}|y_j^2 \oplus b_j^{(s)}\rangle \in \{|0\rangle, |1\rangle, |+\rangle, |-\rangle\}.
   $$
2. *Applying the single-qubit Pauli operator $Y^{b_j^{(s)}}$ to $V_j^{(s)}$ removes $b_j^{(s)}$ deterministically and simultaneously in both bases ($Z$ and $X$), mapping $V_j^{(s)}$ up to global phase to the fixed BB84 state*
   $$
   |\phi(y_j^1, y_j^2)\rangle := H^{y_j^1}|y_j^2\rangle.
   $$
3. *Under verbatim Protocol 2 (Order A, where $\mathcal{A}$ can hold $V^{(s)}$ until $\mathcal{P}$ announces $b^{(s)}$), any causal network adversary on Protocol 2 is **exactly isomorphic** (with zero loss of generality, including arbitrary adversarial modification $\tilde{b}^{(s)}$ of $b^{(s)}$) to a causal quantum comb receiving $k$ sequential copies of $|\Phi_y\rangle = \bigotimes_{j=1}^m |\phi(y_j^1, y_j^2)\rangle$ and outputting $k+1$ registers $\hat{V}^{(1)}, \dots, \hat{V}^{(k+1)}$ each tested by the projective measurement $\{|\Phi_y\rangle\langle\Phi_y|, I - |\Phi_y\rangle\langle\Phi_y|\}$.*
4. *The alternate HEPUF state set $S' = \{|\Phi^-\rangle, |\Psi^+\rangle\}$ is unitarily equivalent to $S$ via the fixed local gate $Z$ on each $V_j$: $(Z \otimes I)|\Phi^+\rangle = |\Phi^-\rangle$ and $(Z \otimes I)|\Psi^-\rangle = -|\Psi^+\rangle$.*

*Proof.*
For $y^2 = 0$ ($|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle) = \frac{1}{\sqrt{2}}(|++\rangle + |--\rangle)$), projecting $P$ onto $H^{y^1}|b\rangle$ occurs with probability $1/2$ and leaves $V$ in $H^{y^1}|b\rangle$. For $y^2 = 1$ ($|\Psi^-\rangle = \frac{1}{\sqrt{2}}(|01\rangle - |10\rangle) = \frac{1}{\sqrt{2}}(|-+\rangle - |+-\rangle)$), projecting $P$ onto $H^{y^1}|b\rangle$ occurs with probability $1/2$ and leaves $V$ in $\pm H^{y^1}|b \oplus 1\rangle$. Since $Y|0\rangle = i|1\rangle$, $Y|1\rangle = -i|0\rangle$, $Y|+\rangle = -i|-\rangle$, and $Y|-\rangle = i|+\rangle$, we have $Y H^{y^1}|c\rangle = e^{i\theta} H^{y^1}|c \oplus 1\rangle$ for all $y^1, c \in \{0,1\}$. Consequently, conjugating incoming $V_j^{(s)}$ by $Y^{b_j^{(s)}}$ yields $|\phi(y_j^1, y_j^2)\rangle$, and for any adversarial output $(\tilde{V}_j^{(s)}, \tilde{b}_j^{(s)})$, $\mathcal{V}$'s acceptance projector $H^{y_j^1}|y_j^2 \oplus \tilde{b}_j^{(s)}\rangle\langle y_j^2 \oplus \tilde{b}_j^{(s)}| H^{y_j^1}$ equals $Y^{\tilde{b}_j^{(s)}} |\phi(y_j^1, y_j^2)\rangle\langle\phi(y_j^1, y_j^2)| Y^{\tilde{b}_j^{(s)}}$, so $\hat{V}_j^{(s)} := Y^{\tilde{b}_j^{(s)}} \tilde{V}_j^{(s)}$ passes $|\phi(y_j^1, y_j^2)\rangle\langle\phi(y_j^1, y_j^2)|$ with the exact same probability. Finally, $b^{(s)}$ is uniformly random and independent of $(y^1, y^2)$, so it can be locally simulated by the adversary once $V_j^{(s)}$ is mapped to $|\phi(y_j^1, y_j^2)\rangle$. $\square$

---

### 3.2 Rejected Sessions, Off-Band Queries, and Passive Eavesdroppers (Theorem 2A & Proposition 2B)

**Theorem 2A (Immediate $r = 1$ Break Under Rejected Sessions or Off-Band Prover Queries).**
*In Protocol 2 as specified in `arXiv:2504.11552` (which has no quantum lock authenticating $\mathcal{V} \to \mathcal{P}$):*
1. *(Exact $r = 1$ verbatim replay attack)* *If the adversary intercepts and retains $V^{(1)}$ in a single rejected session (sending dummy qubits to $\mathcal{V}$), OR directly queries $\mathcal{P}$ once with challenge $x$ pretending to be $\mathcal{V}$, and records $\mathcal{P}$'s announcement $b^{(1)}$, then replaying $(V^{(1)}, b^{(1)})$ verbatim in the next session passes $\mathcal{V}$'s verification with probability $P_{\mathrm{imp}} = 1$, for all $m \ge 1$ and all $\delta \in [0, 1/2]$.*
2. *(Memoryless classical extraction in $r = O(\log m)$ sessions)* *Without long-term quantum memory, across $r$ intercepted/adversary-queried sessions $\mathcal{A}$ applies $Y^{b_j^{(s)}}$ to obtain $|\phi(y_j^1, y_j^2)\rangle^{\otimes r}$ per coordinate $j$. Measuring half of the copies in $Z$ and half in $X$ (identifying the basis as the one with constant outcomes!) recovers $(y_j^1, y_j^2)$ with bit-tuple error $\le 2^{-\lfloor r/2 \rfloor + 1}$, yielding $P_{\mathrm{imp}} \ge 1 - 2m\cdot 2^{-\lfloor r/2 \rfloor}$.*

*Proof.*
By Lemma 3.1(1), once $\mathcal{P}$ outputs $b^{(1)}$, the stored register $V^{(1)}$ is the exact eigenstate $\bigotimes_{j=1}^m H^{y_j^1}|y_j^2 \oplus b_j^{(1)}\rangle$. When $\mathcal{A}$ delivers $(V^{(1)}, b^{(1)})$ in session 2, $\mathcal{V}$ measures $V_j^{(1)}$ in basis $y_j^1$, obtains $a_j^{(2)} = y_j^2 \oplus b_j^{(1)}$ deterministically for every $j$, verifies $a_j^{(2)} \oplus b_j^{(1)} = y_j^2$, and accepts with probability $1$. Note that this attack succeeds **even if Protocol 2 is modified to require receipt acknowledgement before $\mathtt{mode} = 2$** (since $\mathcal{A}$ delivers dummy qubits to trigger $\mathcal{V}$'s receipt acknowledgement, waits for $\mathcal{P}$'s announcement $b^{(1)}$, lets session 1 reject, and replays $(V^{(1)}, b^{(1)})$ in session 2!). For (2), let $r_0 = \lfloor r/2 \rfloor$; measuring $r_0$ copies of $Y^{b_j^{(s)}} V_j^{(s)}$ in $Z$ and $r_0$ copies in $X$ yields constant outcomes in the true basis $y_j^1$ with probability $1$, and constant outcomes in the wrong basis with probability $2 \cdot 2^{-r_0} = 2^{-(r_0 - 1)}$. Hence the wrong basis is ambiguously constant with probability at most $2^{-(r_0 - 1)}$, giving union-bound error at most $m \cdot 2^{-(r_0 - 1)} = 2m\cdot 2^{-\lfloor r/2 \rfloor}$. $\square$

**Proposition 2B (Purely Passive Classical Eavesdropper).**
*If $\mathcal{A}$ observes only the classical channel $(x, b^{(1)}, \dots, b^{(k)}, \mathrm{ver}^{(1)}, \dots, \mathrm{ver}^{(k)})$ without touching the quantum channel $V^{(1)}, \dots, V^{(k)}$, then all $k$ sessions reveal zero information about $(y^1, y^2)$ (by Lemma 3.1(1), $b^{(s)} \sim \mathrm{Unif}(\{0,1\}^m)$ independently of $y$, and every honest session accepts deterministically). Thus even if $\mathcal{A}$ gains quantum injection access in session $k+1$, its optimal impersonation probability remains the single-session bound of `arXiv:2504.11552` Eq. (24):*
$$
P_{\mathrm{imp}}^{\mathrm{on,passive}}(k, m, \delta) \;=\; \left(\frac{1}{2} + \delta\sqrt{\frac{1 + 4\delta^2}{2}}\right)^m \qquad \forall k \ge 0.
$$
$\square$

---

### 3.3 Exact Zero-Gap Causal Soundness and Linear Reuse Threshold for Protocol 2 (Theorem 2C)

Theorem 2A shows that safe challenge reuse in Protocol 2 **requires both** (i) strict abort-on-first-rejection ($r = 0$) and (ii) prover-side query control (e.g., a quantum lock or authenticated $\mathcal{V} \to \mathcal{P}$ trigger preventing off-band queries to $\mathcal{P}$). We now prove our centerpiece exact theorem settling Protocol 2 under these exact assumptions.

**Theorem 2C (Exact Multi-Session Causal Soundness & Optimality for Protocol 2, Order A).**
*In Protocol 2 (verbatim Order A) with strict abort-on-rejection ($r = 0$) and no off-band prover queries, for EVERY $k \ge 0$ earlier accepted sessions reusing challenge $x$, EVERY $m \ge 1$ bipartite pairs per session, and EVERY CPUF bias $\delta \in [0, 1/2)$:*
1. *(Exact Zero-Gap Formula for Unbiased CPUF, $\delta = 0$)* *The exact maximum joint probability over ALL unbounded, coherent, entangled, adaptive multi-qubit quantum network adversaries $\mathcal{A}$ is*
   $$
   \max_{\mathcal{A}} P_{\mathrm{joint}}^{\mathrm{on}}(k, m, 0) \;=\; \left(\frac{2k + 1}{2k + 2}\right)^m \;=\; \left(1 - \frac{1}{2(k+1)}\right)^m.
   $$
2. *(General Bias $\delta \in [0, 1/2)$)* *For all $\delta \in [0, 1/2)$,*
   $$
   \left(1 - \frac{1}{2(k+1)}\right)^m \;\le\; \max_{\mathcal{A}} P_{\mathrm{joint}}^{\mathrm{on}}(k, m, \delta) \;\le\; \left(1 - \frac{(1 - 2\delta)^2}{2(k+1)}\right)^m.
   $$
   *In particular, conditioned on the earlier $k$ sessions passing with probability $\Pr[\mathrm{acc}_{1..k}] \ge 1 - \eta$,*
   $$
   \Pr\big[\mathcal{V} \text{ accepts } \mathcal{A} \text{ in session } k+1 \;\big|\; \mathrm{acc}_{1..k}\big] \;\le\; \frac{1}{1 - \eta}\left(1 - \frac{(1 - 2\delta)^2}{2(k+1)}\right)^m.
   $$
3. *(Sharp Linear Reuse Threshold $k = \Theta(m)$)* *Challenge reuse maintains exponential security $P_{\mathrm{joint}} \le 2^{-\lambda}$ whenever $k \le \frac{(1-2\delta)^2 m}{2\lambda \ln 2} - 1 = o((1-2\delta)^2 m)$, and is broken with probability $\ge 1 - \eta$ (even with $\tilde{b}^{(s)} = b^{(s)}$ unmodified on an authenticated classical channel!) once $k \ge \frac{m}{2\eta} = \omega(m)$.*

*Proof.*
By Lemma 3.1(3), the problem is exactly equivalent to causal $k \to k+1$ cloning/impersonation of $m$ independent BB84 states $|\Phi_y\rangle = \bigotimes_{j=1}^m |\phi(y_j^1, y_j^2)\rangle$ with per-qubit prior weights $w_{00} = (\frac{1}{2}+\delta)^2$, $w_{01} = w_{10} = \frac{1}{4}-\delta^2$, $w_{11} = (\frac{1}{2}-\delta)^2$. The case $k = 0$ is immediate from $\max_\rho \sum_a w_a \langle\psi_a|\rho|\psi_a\rangle = \frac{1}{2} + \delta\sqrt{\frac{1+4\delta^2}{2}}$. Assume now $k \ge 1$.

#### Part I: Explicit Coherent Qutrit Attack Achieving $\big(\frac{2k+1}{2k+2}\big)^m$ for Every $(y^1, y^2) \in \{0,1\}^{2m}$

We execute the following causal strategy independently on each coordinate $j \in \{1, \dots, m\}$, using a single qutrit quantum memory $M_j = \mathrm{span}\{|0\rangle_M, |1\rangle_M, |2\rangle_M\}$ initialized to $|0\rangle_M$, and leaving $b^{(s)}$ unmodified ($\tilde{b}^{(s)} = b^{(s)}$). Define $N := (k+1)(2k+1)$ and the fixed real skew-symmetric generator on $\mathbb{C}^2_V \otimes \mathbb{C}^3_M$:
$$
G := Z_V \otimes \big(|1\rangle\langle 0| - |0\rangle\langle 1|\big)_M + X_V \otimes \big(|2\rangle\langle 0| - |0\rangle\langle 2|\big)_M, \qquad R(\theta) := \exp\!\left(\frac{\theta}{\sqrt{2}}\, G\right) \in SO(6).
$$
Check the exact action of $G$ on any qubit state $|\psi\rangle_V$: defining the orthogonal unit vectors $|\chi(\psi)\rangle := \frac{1}{\sqrt{2}}(Z|\psi\rangle|1\rangle + X|\psi\rangle|2\rangle)$ and $|\chi^\perp(\psi)\rangle := \frac{1}{\sqrt{2}}(Z|\psi\rangle|1\rangle - X|\psi\rangle|2\rangle)$, we have $G(|\psi\rangle|0\rangle) = \sqrt{2}|\chi(\psi)\rangle$, $G|\chi(\psi)\rangle = -\sqrt{2}|\psi\rangle|0\rangle$, and $G|\chi^\perp(\psi)\rangle = 0$. Therefore $R(\theta)$ rotates $\mathrm{span}\{|\psi\rangle|0\rangle, |\chi(\psi)\rangle\}$ by $\theta$ and fixes $|\chi^\perp(\psi)\rangle$:
$$
R(\theta)\big(|\psi\rangle|0\rangle\big) = \cos\theta\,|\psi\rangle|0\rangle + \frac{\sin\theta}{\sqrt{2}}\big(Z|\psi\rangle|1\rangle + X|\psi\rangle|2\rangle\big),
$$
$$
R(\theta)\big(Z|\psi\rangle|1\rangle\big) = -\frac{\sin\theta}{\sqrt{2}}|\psi\rangle|0\rangle + \frac{1+\cos\theta}{2}\,Z|\psi\rangle|1\rangle - \frac{1-\cos\theta}{2}\,X|\psi\rangle|2\rangle,
$$
and symmetrically for $X|\psi\rangle|2\rangle$ with $Z|1\rangle \leftrightarrow X|2\rangle$. Notice that for any BB84 state $|\phi(y^1, y^2)\rangle$:
- If $y^1 = 0$: $Z|\phi\rangle = (-1)^{y^2}|\phi\rangle$ (accepted by $\mathcal{V}$) and $X|\phi\rangle = |\phi^\perp\rangle$ (rejected by $\mathcal{V}$);
- If $y^1 = 1$: $X|\phi\rangle = (-1)^{y^2}|\phi\rangle$ (accepted by $\mathcal{V}$) and $Z|\phi\rangle = \pm|\phi^\perp\rangle$ (rejected by $\mathcal{V}$).

*Sessions $s = 1, \dots, k-1$:* Upon observing $V^{(s)}$ and $b^{(s)}$, $\mathcal{A}$ conjugates $V^{(s)}$ by $Y^{b^{(s)}}$ (to obtain $|\phi(y^1, y^2)\rangle$), applies $R(\theta_s)$ to $(V^{(s)}, M)$, conjugates the outgoing qubit back by $Y^{b^{(s)}}$, and delivers it to $\mathcal{V}$, where $\theta_s \in (0, \pi/2)$ is chosen by
$$
\tan\frac{\theta_s}{2} \;:=\; \frac{\sqrt{2}}{\sqrt{N - s(s-1)} + \sqrt{N - s(s+1)}}.
$$
By direct induction on $s = 0, 1, \dots, k-1$, we verify that the unnormalized post-acceptance memory state is
$$
|m_s(y^1, y^2)\rangle = c_0(s)|0\rangle_M + (-1)^{y^2} c_1(s)|1 + y^1\rangle_M, \qquad c_0(s) = \sqrt{\frac{N - s(s+1)}{N}}, \quad c_1(s) = \frac{s}{\sqrt{N}}.
$$
Base case $s = 0$: $c_0(0) = 1$, $c_1(0) = 0$. For the inductive step $s-1 \to s$, projecting the outgoing qubit onto $\langle\phi(y^1, y^2)|$ yields
$$
c_0(s) = c_0(s-1)\cos\theta_s - c_1(s-1)\frac{\sin\theta_s}{\sqrt{2}}, \qquad c_1(s) = c_0(s-1)\frac{\sin\theta_s}{\sqrt{2}} + c_1(s-1)\frac{1+\cos\theta_s}{2},
$$
while the rejected component has amplitude $r(s) = c_0(s-1)\frac{\sin\theta_s}{\sqrt{2}} - c_1(s-1)\frac{1-\cos\theta_s}{2}$. Subtracting the two equations yields the exact angle-independent identity $c_1(s) - r(s) = c_1(s-1)$. Substituting $t_s = \tan(\theta_s/2)$ (so $\sin\theta_s = \frac{2t_s}{1+t_s^2}$, $\frac{1-\cos\theta_s}{2} = \frac{t_s^2}{1+t_s^2}$) into $r(s) = \frac{1}{\sqrt{N}}$ gives the quadratic $s\,t_s^2 - \sqrt{2(N - s(s-1))}\,t_s + 1 = 0$, whose smaller positive root is precisely $\frac{\sqrt{2(N-s(s-1))} - \sqrt{2(N-s(s+1))}}{2s} = \frac{\sqrt{2}}{\sqrt{N-s(s-1)} + \sqrt{N-s(s+1)}} = t_s$. Hence $r(s) = \frac{1}{\sqrt{N}}$, $c_1(s) = c_1(s-1) + \frac{1}{\sqrt{N}} = \frac{s}{\sqrt{N}}$, and by unitarity of $R(\theta_s)$, $c_0(s)^2 + c_1(s)^2 = c_0(s-1)^2 + c_1(s-1)^2 - r(s)^2 = 1 - \frac{s}{N}$, forcing $c_0(s) = \sqrt{1 - \frac{s(s+1)}{N}}$.

*Session $k$ and Session $k+1$:* Entering session $k$, $\mathcal{A}$ holds $|u_x\rangle := |\phi_x\rangle_{V_k} \otimes |m_{k-1}(x)\rangle_M$ for $x \in \{00, 01, 10, 11\}$. Its $4 \times 4$ Gram matrix $G_{\mathrm{in}} = G_{\mathrm{mem}} \odot G_1$ has diagonal $c_0(k-1)^2 + c_1(k-1)^2$, opposite-bit entries $0$, and cross-basis entries $\pm \frac{1}{\sqrt{2}} c_0(k-1)^2$, so its eigenvalues are
$$
e_{\mathrm{low}} = c_1(k-1)^2 = \frac{(k-1)^2}{N} \quad (\text{mult. } 2), \qquad e_{\mathrm{high}} = 2 c_0(k-1)^2 + c_1(k-1)^2 = \frac{3(k+1)}{2k+1} \quad (\text{mult. } 2),
$$
using $2(N - k(k-1)) + (k-1)^2 = 2(k^2+4k+1) + (k-1)^2 = 3(k+1)^2$. We now apply the optimal $D_4$-covariant rank-2 CPTP map $\mathcal{E}_k : \mathbb{C}^2_{V_k}\otimes\mathbb{C}^3_M \to \mathbb{C}^2_{B_k} \otimes \mathbb{C}^2_{B_{k+1}}$ mapping $|u_x\rangle$ to $|\phi_x\rangle|\phi_x\rangle$ (conjugating $B_k$ back by $Y^{b^{(k)}}$ and keeping $B_{k+1}$ in quantum memory for session $k+1$ with $\tilde{b}^{(k+1)} = 0$). By exact primal-dual SDP optimality on the 4-state Gram matrix $G_{\mathrm{in}}$ with target Gram matrix $G_{\mathrm{t}} = G_1 \odot G_1$:
- The dual operator $Y = y_{\mathrm{low}} \Pi_{\mathrm{low}} + y_{\mathrm{high}} \Pi_{\mathrm{high}}$ with $y_{\mathrm{low}} = \frac{k-1}{8(k+1)}$ and $y_{\mathrm{high}} = \frac{3}{8}$ satisfies $s_1 = e_{\mathrm{low}}/y_{\mathrm{low}} = \frac{8(k-1)}{2k+1}$, $s_2 = e_{\mathrm{high}}/y_{\mathrm{high}} = \frac{8(k+1)}{2k+1}$, so $s_1 + 3 s_2 = 16$ and $3 s_1 + s_2 = \frac{16(2k-1)}{2k+1} \le 16$, yielding $\lambda_{\max}\big(\frac{1}{4}(U^T Y^{-1} U)\odot G_{\mathrm{t}}\big) = 1$ with 2-dimensional unit eigenspace $\mathrm{span}(G_1)$ and trace $\Tr(Y) = 2 y_{\mathrm{low}} + 2 y_{\mathrm{high}} = \frac{2k+1}{2k+2}$.
- The complementary rank-2 Choi matrix $J_{\mathrm{opt}} = \frac{2k+1}{16(k+1)} \sum_{r=1}^2 |z_r\rangle\langle z_r|$ constructed from the two unit eigenvectors $\{w^{(1)}, w^{(2)}\}$ of $\frac{1}{4}(U^T Y^{-1} U)\odot G_{\mathrm{t}}$ with eigenvalue $1$, where $|z_r\rangle := \sum_{x=0}^3 w^{(r)}_x (Y^{-1} U_q |x\rangle) \otimes |\phi_x\phi_x\rangle$, satisfies $\Tr_{B_k B_{k+1}}(J_{\mathrm{opt}}) = I_{\mathrm{span}(U)}$ (strictly trace-preserving!) and achieves, identically for **each** of the four BB84 states $x \in \{00, 01, 10, 11\}$,
  $$
  p_{\mathrm{win}}(x) = \frac{1}{8}\Big(c_1(k-1) + \sqrt{3\big(2 c_0(k-1)^2 + c_1(k-1)^2\big)}\Big)^2 = \frac{1}{8}\left(\frac{(k-1) + 3(k+1)}{\sqrt{N}}\right)^2 = \frac{4(2k+1)^2}{8(k+1)(2k+1)} = \frac{2k+1}{2k+2}.
  $$
  (When $k = 1$, $c_1(0) = 0$, $G_{\mathrm{in}} = G_1$ has rank $2$, and $\mathcal{E}_1$ is the exact $1 \to 2$ optimal BB84 cloner achieving $p_{\mathrm{win}}(x) = 3/4$.) Executing this strategy independently across all $m$ qubits achieves exact joint probability $\big(\frac{2k+1}{2k+2}\big)^m$ for every $y \in \{0,1\}^{2m}$ and hence every bias $\delta \in [0, 1/2]$.

#### Part II: Matching Exact Upper Bound via Coherent $D_4$-Twirling, Bellman Dual Recursion, and Tensor-Power Comb Duality

We first prove that for $m = 1$ and $\delta = 0$, **every** causal quantum comb $C$ on $(A_1 B_1 \cdots A_k B_k B_{k+1})$ satisfies $\Tr(M^{(k)} C) \le \frac{2k+1}{2k+2}$, where $M^{(k)} = \frac{1}{4}\sum_{x=0}^3 |\phi_x\rangle\langle\phi_x|^{\otimes (2k+1)}$.

*Step 1 (Stinespring dilation and coherent $D_4$-twirling).* Purify $C$ to a sequence of isometries $V_1 : A_1 \to B_1 M_1$, $V_s : M_{s-1} A_s \to B_s M_s$ ($s = 2, \dots, k$), and $V_{k+1} : M_k \to B_{k+1} E$ (note that conditioning on the classical "all accept" outcome fixes every earlier verifier outcome to `accept`, so adapting on acceptance cannot increase the joint all-accept event). Let $D_4 = \langle X, Z, H \rangle \subset O(2)$ be the 8-element real orthogonal symmetry group of the BB84 states: every $g \in D_4$ satisfies $g|\phi_x\rangle = \chi_g(x)|\phi_{\pi_g(x)}\rangle$ with $\chi_g(x) \in \{\pm 1\}$. Adjoining a control register initialized in $|+\rangle_C = \frac{1}{\sqrt{8}}\sum_{g \in D_4}|g\rangle_C$ and replacing $V_s$ by $\tilde{V}_s = \sum_{g \in D_4} |g\rangle\langle g|_C \otimes (g^\dagger_{B_s} \otimes I) V_s (I \otimes g_{A_s})$ (and $\tilde{V}_{k+1} = \sum_g |g\rangle\langle g|_C \otimes (g^\dagger_{B_{k+1}} \otimes I)V_{k+1}$) preserves the winning probability $\Tr(M^{(k)} C)$ exactly. Because input $g|\phi_x\rangle$ and output projection $\langle\phi_x|g^\dagger$ contribute phase $\chi_g(x)^2 = +1$ at every step $s$, the unnormalized post-acceptance memory states satisfy
$$
|\tilde{m}_s(x)\rangle = \frac{1}{\sqrt{8}}\sum_{g \in D_4} |g\rangle_C \otimes |m_s(\pi_g(x))\rangle,
$$
with NO relative phase flips! Therefore, for every $s \in \{0, 1, \dots, k\}$, the $4 \times 4$ Gram matrix $\tilde{G}_s[x, y] = \langle\tilde{m}_s(x)|\tilde{m}_s(y)\rangle$ is real, symmetric, and invariant under the full symmetry group $D_4$ of the square $\{0, 1, +, -\}$. Consequently, $\tilde{G}_s$ is diagonalized by the orthogonal basis $v_0 = (1,1,1,1)$, $v_B = (1,1,-1,-1)$, $v_Z = (1,-1,0,0)$, $v_X = (0,0,1,-1)$ with non-negative eigenvalues $(4a_s^2, 4b_s^2, 2g_s^2, 2g_s^2)$. Choosing an orthonormal basis $\{|0\rangle, |B\rangle, |1\rangle, |2\rangle\}$ of $\mathrm{span}\{|\tilde{m}_s(x)\rangle\}$, we have the exact canonical form
$$
|\tilde{m}_s(0)\rangle = a_s|0\rangle + b_s|B\rangle + g_s|1\rangle, \qquad |\tilde{m}_s(1)\rangle = a_s|0\rangle + b_s|B\rangle - g_s|1\rangle,
$$
$$
|\tilde{m}_s(+)\rangle = a_s|0\rangle - b_s|B\rangle + g_s|2\rangle, \qquad |\tilde{m}_s(-)\rangle = a_s|0\rangle - b_s|B\rangle - g_s|2\rangle,
$$
with $a_s, b_s, g_s \ge 0$, initial state $(a_0, b_0, g_0) = (1, 0, 0)$, and survival probability $S_s = a_s^2 + b_s^2 + g_s^2$.

*Step 2 (Exact Bellman base case $j = 0$).* At the final step $V_{k+1} : M_k \to B_{k+1} E$ (with no input qubit), the winning probability from $(a_k, b_k, g_k)$ is $\max_{\mathcal{E}} \frac{1}{4}\sum_{x=0}^3 \langle\phi_x|\mathcal{E}(|\tilde{m}_k(x)\rangle\langle\tilde{m}_k(x)|)|\phi_x\rangle$. By SDP duality, this equals $\min \Tr(Y)$ subject to $Y \otimes I_{B_{k+1}} \ge \frac{1}{4}\sum_x |\tilde{m}_k(x)\rangle\langle\tilde{m}_k(x)| \otimes |\phi_x\rangle\langle\phi_x|$, i.e., $\lambda_{\max}\big(\frac{1}{4}(U_k^T Y^{-1} U_k) \odot G_1\big) \le 1$. Taking $Y = \mathrm{diag}(y_0, y_1, y_2, y_2)$ in the $\{|0\rangle, |B\rangle, |1\rangle, |2\rangle\}$ basis and setting $u_0 = a_k^2/y_0$, $u_1 = b_k^2/y_1$, $u_2 = g_k^2/y_2$, the $4 \times 4$ matrix $\frac{1}{4}(U_k^T Y^{-1} U_k) \odot G_1 = \frac{1}{4}[(u_0+u_1+u_2)I_4 + (u_0-u_1)(G_1 - I_4)]$ has eigenvalues $\frac{2u_0 + u_2}{4}$ (on $\mathrm{span}(G_1)$) and $\frac{2u_1 + u_2}{4}$ (on $\mathrm{span}(G_1)^\perp$). Setting $u_0 = u_1 = (4 - u_2)/2$ gives
$$
V_0(a_k, b_k, g_k) \;\le\; \min_{u_2 \in (0, 4)} \left(\frac{2(a_k^2 + b_k^2)}{4 - u_2} + \frac{2 g_k^2}{u_2}\right) \;=\; \frac{1}{2}\Big(\sqrt{a_k^2 + b_k^2} + g_k\Big)^2.
$$
By AM–GM, for any $\lambda > 0$,
$$
V_0(a_k, b_k, g_k) \;\le\; \alpha_0 (a_k^2 + b_k^2) + \gamma_0 g_k^2, \qquad \alpha_0 = \beta_0 := \frac{1 + \lambda}{2}, \quad \gamma_0 := \frac{1 + \lambda^{-1}}{2}.
$$

*Step 3 (Exact single-step Bellman dual recursion).* For any $\alpha, \beta, \gamma > 0$, define the positive semidefinite $4 \times 4$ matrix
$$
K(\alpha, \beta, \gamma) := \frac{\alpha}{16}|v_0\rangle\langle v_0| + \frac{\beta}{16}|v_B\rangle\langle v_B| + \frac{\gamma}{8}\big(|v_Z\rangle\langle v_Z| + |v_X\rangle\langle v_X|\big),
$$
whose eigenvalues on the normalized eigenvectors $\hat{v}_0 = v_0/2$, $\hat{v}_B = v_B/2$, $\hat{v}_Z = v_Z/\sqrt{2}$, $\hat{v}_X = v_X/\sqrt{2}$ are $(\frac{\alpha}{4}, \frac{\beta}{4}, \frac{\gamma}{4}, \frac{\gamma}{4})$. Directly from the canonical form, $\alpha a_s^2 + \beta b_s^2 + \gamma g_s^2 = \sum_{x, y=0}^3 K[x, y] \langle \tilde{m}_s(x) | \tilde{m}_s(y) \rangle$. Writing $|u_x\rangle := |\tilde{m}_{s-1}(x)\rangle \otimes |\phi_x\rangle$ (which has real coordinates in the canonical basis) and letting $J_{\tilde{V}_s} = \Tr_{M_s}(|\tilde{V}_s\rangle\!\rangle\langle\!\langle\tilde{V}_s|) \ge 0$ be the Choi matrix of the complex isometry $\tilde{V}_s$ (satisfying $\Tr_{B_s}(J_{\tilde{V}_s}) = I_{\mathrm{in}}$), we have
$$
\alpha a_s^2 + \beta b_s^2 + \gamma g_s^2 \;=\; \Tr\big(J_{\tilde{V}_s} M_K\big), \qquad M_K := \sum_{x, y=0}^3 K[x, y]\,|u_x\rangle\langle u_y| \otimes |\phi_x\rangle\langle\phi_y| \;\ge\; 0.
$$
Therefore, for any $Y \ge 0$ on $\mathcal{H}_{\mathrm{in}}$ satisfying $Y \otimes I_{B_s} \ge M_K$, we have $\alpha a_s^2 + \beta b_s^2 + \gamma g_s^2 \le \Tr(Y)$. Now compute the Gram matrix $G_{\mathrm{in}} = U^T U = \tilde{G}_{s-1} \odot G_1$: it equals $(a_{s-1}^2 + b_{s-1}^2 + g_{s-1}^2) I_4 + (a_{s-1}^2 - b_{s-1}^2)(G_1 - I_4)$, with eigenvalues $e_+ = 2 a_{s-1}^2 + g_{s-1}^2$ (mult. $2$, on $\Pi_+ = \frac{1}{2} G_1$) and $e_- = 2 b_{s-1}^2 + g_{s-1}^2$ (mult. $2$, on $\Pi_- = I_4 - \frac{1}{2} G_1$). Choose $Y = y_+ \Pi_+^{\mathrm{in}} + y_- \Pi_-^{\mathrm{in}}$ on $\mathrm{span}\{|u_x\rangle\}$ with $y_+ = e_+/u_+$, $y_- = e_-/u_-$ for positive parameters $u_+, u_- > 0$. Then $U^T Y^{-1} U = \frac{u_+ + u_-}{2} I_4 + \frac{u_+ - u_-}{2}(G_1 - I_4)$. Taking the Hadamard product with $G_1$ (using $(G_1 - I_4) \odot G_1$ has diagonal $0$, opp-bit $0$, and all cross-basis entries $+\frac{1}{2}$!) gives
$$
A := (U^T Y^{-1} U) \odot G_1 = u_+ |\hat{v}_0\rangle\langle\hat{v}_0| + u_- |\hat{v}_B\rangle\langle\hat{v}_B| + \frac{u_+ + u_-}{2}\big(|\hat{v}_Z\rangle\langle\hat{v}_Z| + |\hat{v}_X\rangle\langle\hat{v}_X|\big).
$$
Notice that $A$ and $K(\alpha, \beta, \gamma)$ are **simultaneously diagonal** in $\{\hat{v}_0, \hat{v}_B, \hat{v}_Z, \hat{v}_X\}$! Hence $Y \otimes I_{B_s} \ge M_K \iff K^{1/2} A K^{1/2} \le I_4$ holds (for all $(a_{s-1}, b_{s-1}, g_{s-1}) \in \mathbb{R}_{\ge 0}^3$, extending to $e_+ = 0$ or $e_- = 0$ by continuity of $Y \otimes I - M_K$) if and only if
$$
\frac{\alpha}{4} u_+ \le 1, \qquad \frac{\beta}{4} u_- \le 1, \qquad \frac{\gamma}{4}\cdot \frac{u_+ + u_-}{2} \le 1.
$$
Setting $\alpha' := 4/u_+$, $\beta' := 4/u_-$, and $\gamma' := \frac{2}{u_+} + \frac{2}{u_-} = \frac{\alpha' + \beta'}{2}$, we obtain $\Tr(Y) = 2 y_+ + 2 y_- = \alpha' a_{s-1}^2 + \beta' b_{s-1}^2 + \gamma' g_{s-1}^2$ whenever
$$
\alpha' \ge \alpha, \qquad \beta' \ge \beta, \qquad \frac{1}{\alpha'} + \frac{1}{\beta'} \le \frac{2}{\gamma}.
$$
At the root step $s = 1$ (where $a_0 = 1, b_0 = 0, g_0 = 0$, so $e_- = 0$ and $u_- = 0$), the constraint reduces directly to $u_+ \le \min(4/\alpha, 8/\gamma)$, giving $\Tr(Y) = 2 y_+ = \max(\alpha, \gamma/2)$.

*Step 4 (Exact closed-form Möbius solution).* Fix $k \ge 1$ and set $\alpha := \frac{2k+1}{2k+2}$. Choose $\lambda = \frac{k}{k+1}$ at $j = 0$, which yields
$$
\alpha_0 = \beta_0 = \alpha = \frac{2k+1}{2k+2}, \qquad \gamma_0 = \frac{1 + \frac{k+1}{k}}{2} = \frac{2k+1}{2k} = \left(1 + \frac{1}{k}\right)\alpha.
$$
For $j = 1, \dots, k-1$, keep $\alpha_j := \alpha$ constant and define $\beta_j := \tilde{\beta}_j \alpha$, $\gamma_j := \tilde{\gamma}_j \alpha$ by
$$
\tilde{\gamma}_j := 1 + \frac{1}{k - j} = \frac{k - j + 1}{k - j}, \qquad \tilde{\beta}_j := \frac{k - j + 2}{k - j}.
$$
Check every constraint identically for all $j = 1, \dots, k-1$:
- $\alpha_j = \alpha = \alpha_{j-1}$ and $\tilde{\beta}_j = 1 + \frac{2}{k-j} > 1 + \frac{2}{k-j+1} = \tilde{\beta}_{j-1}$ (with $\tilde{\beta}_0 = 1 < 1 + \frac{2}{k-1} = \tilde{\beta}_1$);
- $\frac{1}{\alpha_j} + \frac{1}{\beta_j} = \frac{1}{\alpha}\left(1 + \frac{k-j}{k-j+2}\right) = \frac{1}{\alpha}\cdot \frac{2(k-j+1)}{k-j+2} = \frac{2}{\tilde{\gamma}_{j-1}\alpha} = \frac{2}{\gamma_{j-1}}$ (tight!);
- $\frac{\alpha_j + \beta_j}{2} = \frac{\alpha}{2}\left(1 + \frac{k-j+2}{k-j}\right) = \frac{k-j+1}{k-j}\alpha = \gamma_j$ (exact!).

At $j = k - 1$, $\tilde{\gamma}_{k-1} = 1 + \frac{1}{1} = 2$, so $\gamma_{k-1} = 2\alpha$. Applying the root step $j = k$ at $(a_0, b_0, g_0) = (1, 0, 0)$ gives
$$
\Tr(M^{(k)} C) \;\le\; \max\!\left(\alpha_{k-1},\; \frac{\gamma_{k-1}}{2}\right) \;=\; \max(\alpha, \alpha) \;=\; \frac{2k+1}{2k+2}.
$$
*(Concrete dual comb examples: at $k = 1$, $Z_1 = \frac{3}{8} I_{A_1}$ gives $\Tr(Z_1) = 3/4$; at $k = 2$, the explicit Jucys–Murphy operator $Z_2 = \frac{5}{48}(I + \mathrm{SWAP}_{A_1 A_2} + \mathrm{SWAP}_{B_1 A_2})$ satisfies $Z_2 \otimes I_{B_2 B_3} \ge M^{(2)}$ and $\Tr_{A_2}(Z_2) = \frac{5}{12} I_{A_1 B_1}$, giving $Z_1 = \frac{5}{12} I_{A_1}$ and $\Tr(Z_1) = 5/6$.)*

*Step 5 (Exact lift to $m$ qubits and arbitrary bias $\delta \in [0, 1/2)$).* For $m = 1$, the causal comb SDP $\max_C \Tr(M^{(k)} C)$ satisfies Slater's condition strictly, so by strong SDP duality there exist PSD dual operators $Z_1, \dots, Z_k \ge 0$ (on $A_1 B_1 \cdots A_s$) satisfying $Z_k \otimes I_{B_k B_{k+1}} \ge M^{(k)}$, $Z_{s-1} \otimes I_{B_{s-1}} \ge \Tr_{A_s}(Z_s)$, and $\Tr(Z_1) = \frac{2k+1}{2k+2}$. For arbitrary bias $\delta \in [0, 1/2)$, each single-qubit target $M^{(k)}(\delta) = \sum_{a=0}^3 w_a |\phi_a\rangle\langle\phi_a|^{\otimes (2k+1)}$ decomposes as a convex combination
$$
M^{(k)}(\delta) = (1 - 2\delta)^2 M^{(k)} + \sum_{a=0}^3 \Big(w_a - \big(\tfrac{1}{2} - \delta\big)^2\Big) |\phi_a\rangle\langle\phi_a|^{\otimes (2k+1)},
$$
where every coefficient $w_a - (\frac{1}{2}-\delta)^2 \ge 0$. For each pure state $|\phi_a\rangle$, $Z_s^{(a)} := |\phi_a\rangle\langle\phi_a|^{\otimes (2s-1)} \ge 0$ is trivially a valid dual comb certificate for $|\phi_a\rangle\langle\phi_a|^{\otimes (2k+1)}$ with $\Tr(Z_1^{(a)}) = 1$. Therefore
$$
Z_s(\delta) := (1 - 2\delta)^2 Z_s + \sum_{a=0}^3 \Big(w_a - \big(\tfrac{1}{2} - \delta\big)^2\Big) Z_s^{(a)} \;\ge\; 0
$$
is a valid PSD dual comb for $M^{(k)}(\delta)$ with $\Tr(Z_1(\delta)) = (1 - 2\delta)^2 \frac{2k+1}{2k+2} + (1 - (1-2\delta)^2) = 1 - \frac{(1-2\delta)^2}{2(k+1)}$. Taking the $m$-fold tensor power $(Z_1(\delta)^{\otimes m}, \dots, Z_k(\delta)^{\otimes m})$ preserves every PSD inequality ($P \ge Q \ge 0 \implies P^{\otimes m} \ge Q^{\otimes m}$) and every partial-trace inequality ($\Tr_{A_s^m}(Z_s(\delta)^{\otimes m}) = (\Tr_{A_s}(Z_s(\delta)))^{\otimes m}$), proving that for **every** coherent $m$-qubit causal quantum adversary $\mathcal{A}$,
$$
P_{\mathrm{joint}}^{\mathrm{on}}(k, m, \delta) \;\le\; \Tr\big(Z_1(\delta)^{\otimes m}\big) \;=\; \left(1 - \frac{(1 - 2\delta)^2}{2(k+1)}\right)^m.
$$
The conditional bound follows immediately from Bayes' rule $P_{\mathrm{imp}\mid\mathrm{acc}} = P_{\mathrm{joint}} / \Pr[\mathrm{acc}_{1..k}]$. $\square$

---

### 3.4 Protocol 2 Modified with a Receipt-Before-$\mathtt{mode} = 2$ Causality Barrier (Theorem 2D)

One might conjecture that modifying Protocol 2 so that $\mathcal{V}$ must authenticate receipt of $\tilde{V}^{(s)}$ **before** $\mathcal{P}$ executes $\mathtt{mode} = 2$ and announces $b^{(s)}$ (Order B) would prevent coherent amplitude accumulation across sessions, since $\mathcal{A}$ does not know $b^{(s)}$ when acting on $V^{(s)}$. We prove that while this causality barrier slows the attack by a factor of $\approx 2$, it **does not** eliminate the $\Theta(m)$ reuse limit!

**Theorem 2D (Linear Reuse Threshold Persists Under a Receipt-Before-$\mathtt{mode} = 2$ Barrier, Order B).**
*In Protocol 2 modified so that $\mathcal{A}$ must deliver $\tilde{V}^{(s)}$ before $\mathcal{P}$ executes $\mathtt{mode} = 2$ and announces $b^{(s)}$ (even with an authenticated classical channel $\mathcal{P} \to \mathcal{V}$, strict abort-on-rejection $r = 0$, and no off-band prover queries):*
1. *(Upper bound)* *Since every Order-B adversary is a valid Order-A adversary,*
   $$
   \max_{\mathcal{A} \in \mathrm{Order\,B}} P_{\mathrm{joint}}^{\mathrm{on,B}}(k, m, \delta) \;\le\; \left(1 - \frac{(1 - 2\delta)^2}{2(k+1)}\right)^m.
   $$
2. *(Explicit Lower Bound — Pairwise Phase-Kickback Attack)* *For every $k \ge 3$ (writing $K := \lfloor (k-1)/2 \rfloor \ge 1$, so $2K + 1 \le k$), every $m \ge 1$, and every $\delta \in [0, 1/2]$, there exists an explicit Order-B causal quantum attack (using a qutrit memory per coordinate and never altering $b^{(s)}$) achieving*
   $$
   P_{\mathrm{joint}}^{\mathrm{on,B}}(k, m, \delta) \;\ge\; \left(\frac{K}{K + 1}\right)^m \;\ge\; \left(1 - \frac{2}{k}\right)^m
   $$
   *(and for $k \in \{1, 2\}$, $P_{\mathrm{joint}}^{\mathrm{on,B}} \ge (3/4)^m$ via covariant $1 \to 2$ BB84 cloning).*
*Hence the sharp reuse threshold remains $k = \Theta(m)$ even with a receipt-before-measurement barrier.*

*Proof.*
For $k = 1$ (or $k = 2$ forwarding session 1 untouched), the optimal $1 \to 2$ BB84 cloner is $D_4$-covariant (commuting with $Y$), so it acts on $V^{(1)}$ before $b^{(1)}$ is announced, and afterward $\mathcal{A}$ applies $Y^{b^{(1)}}$ to the kept clone to achieve $(3/4)^m$.

For $k \ge 3$, let $K = \lfloor (k-1)/2 \rfloor \ge 1$ (forwarding any remaining $k - (2K+1) \in \{0, 1\}$ sessions untouched) and set $N := K(K+1)$. On each coordinate $j$, $\mathcal{A}$ maintains a qutrit memory $M = \mathrm{span}\{|0\rangle, |Z\rangle, |X\rangle\}$ initialized to $|0\rangle$. Define the controlled-Pauli unitary $D_{ZX}$ on $\mathbb{C}^2_V \otimes \mathbb{C}^3_M$ by
$$
D_{ZX} := I_V \otimes |0\rangle\langle 0|_M + Z_V \otimes |Z\rangle\langle Z|_M + X_V \otimes |X\rangle\langle X|_M,
$$
and the $3 \times 3$ orthogonal memory rotation $R_{\mathrm{mem}}(\theta) := \exp\big(\frac{\theta}{\sqrt{2}}((|Z\rangle+|X\rangle)\langle 0| - |0\rangle(\langle Z|+\langle X|))\big)$. We process $K$ pairs of sessions $(2r-1, 2r)$ for $r = 1, \dots, K$, choosing $\tan(\theta_r/2) := \frac{\sqrt{2}}{\sqrt{N - r(r-1)} + \sqrt{N - r(r+1)}}$:
- *Inductive hypothesis before pair $r$:* The unnormalized memory state is $|m_{r-1}(y^1)\rangle = c_0(r-1)|0\rangle + c_1(r-1)|B_{y^1}\rangle$ (where $|B_0\rangle := |Z\rangle$, $|B_1\rangle := |X\rangle$), **strictly independent of $y^2$**, with $c_0(r-1) = \sqrt{1 - \frac{r(r-1)}{N}}$ and $c_1(r-1) = \frac{r-1}{\sqrt{N}}$.
- *Odd session $2r-1$ (before $b_{2r-1}$ is known):* $\mathcal{A}$ applies $D_{ZX}(I_V \otimes R_{\mathrm{mem}}(\theta_r))$ to $(V_{2r-1}, M)$ and delivers $\tilde{V}_{2r-1}$ to $\mathcal{V}$. Expanding $R_{\mathrm{mem}}(\theta_r)|m_{r-1}(y^1)\rangle = c_0(r)|0\rangle + c_1(r)|B_{y^1}\rangle + r(r)|B_{1-y^1}\rangle$ (by the exact same algebra as Theorem 2C, with $c_1(r) = \frac{r}{\sqrt{N}}$, $r(r) = \frac{1}{\sqrt{N}}$, $c_0(r) = \sqrt{1 - \frac{r(r+1)}{N}}$):
  - On $|0\rangle$: $I_V$ leaves $V_{2r-1}$ undisturbed (accepted with prob $1$).
  - On $|B_{y^1}\rangle$: the matched Pauli ($Z_V$ if $y^1=0$, $X_V$ if $y^1=1$) leaves $V_{2r-1} = H^{y^1}|y^2 \oplus b_{2r-1}\rangle$ **undisturbed** (accepted with prob $1$) while kicking back the exact eigenphase $(-1)^{y^2 \oplus b_{2r-1}}$ onto $|B_{y^1}\rangle$!
  - On $|B_{1-y^1}\rangle$: the mismatched Pauli flips $V_{2r-1}$ to the orthogonal state (rejected with prob $r(r)^2 = 1/N$).
  Hence, conditioned on acceptance in session $2r-1$, $M$ holds $c_0(r)|0\rangle + (-1)^{y^2 \oplus b_{2r-1}} c_1(r)|B_{y^1}\rangle$.
- *Even session $2r$ (before $b_{2r}$ is known — ZERO rejection probability!):* $\mathcal{A}$ applies $D_{ZX}$ alone to $(V_{2r}, M)$ and delivers $\tilde{V}_{2r}$ to $\mathcal{V}$. Because the state has **zero** amplitude on $|B_{1-y^1}\rangle$, session $2r$ is accepted with **probability $1$** (zero rejection!) and kicks back a second phase $(-1)^{y^2 \oplus b_{2r}}$ onto $|B_{y^1}\rangle$! After $\mathcal{P}$ announces $b_{2r}$, $\mathcal{A}$ applies the classical-controlled phase $(-1)^{b_{2r-1} \oplus b_{2r}}$ to $\{|Z\rangle, |X\rangle\}$. The total phase on $|B_{y^1}\rangle$ is
  $$
  (-1)^{y^2 \oplus b_{2r-1}} \cdot (-1)^{y^2 \oplus b_{2r}} \cdot (-1)^{b_{2r-1} \oplus b_{2r}} = (-1)^{2 y^2 + 2 b_{2r-1} + 2 b_{2r}} = +1,
  $$
  canceling $y^2$ identically and restoring $|m_r(y^1)\rangle = c_0(r)|0\rangle + c_1(r)|B_{y^1}\rangle$!

After $K$ pairs, $c_0(K) = \sqrt{1 - \frac{K(K+1)}{K(K+1)}} = 0$ and $c_1(K)^2 = \frac{K^2}{K(K+1)} = \frac{K}{K+1}$. Thus the memory sits in the **exact orthogonal basis-indicator state** $|Z\rangle$ (if $y^1 = 0$) or $|X\rangle$ (if $y^1 = 1$), with survival probability $\frac{K}{K+1}$! In session $2K+1$ (still before $b_{2K+1}$ is known!), $\mathcal{A}$ applies a controlled CNOT copying $V_{2K+1}$ in the $Z$-basis (controlled on $|Z\rangle$) or in the $X$-basis (controlled on $|X\rangle$) into an ancilla qubit: this causes **zero disturbance** (accepted with probability $1$), and measuring the ancilla in basis $y^1$ yields $y^2 \oplus b_{2K+1}$, from which $b_{2K+1}$ reveals $y^2$ with zero error. In session $k+1$, $\mathcal{A}$ prepares the exact state $H^{y^1}|y^2\rangle$ with $\tilde{b}^{(k+1)} = 0$ and passes with probability $1$. Multiplying over all $m$ coordinates gives exact joint probability $\big(\frac{K}{K+1}\big)^m$. $\square$

### 3.5 Relation to HLPUF Challenge Reusability (`arXiv:2110.09469`)

In `arXiv:2110.09469` (Supplementary Material, Theorem 2 / `thm:chall_reuse_mult`), Chakraborty, Doosti, and Kashefi proved a challenge-reusability bound $P_{\mathrm{forge}} \le \epsilon_1(m) + k 2^{-m}$ for prepare-and-measure BB84 HLPUFs under the explicit hypothesis that *each earlier reused session passes verification with overwhelming probability $1 - \mathrm{negl}(m)$*. Our Theorem 2C explains the exact boundary of that hypothesis:
- If an adversary is restricted to per-session disturbance $\mathrm{negl}(m)$, then total leakage over $\mathrm{poly}(m)$ sessions is indeed negligible.
- However, an unconstrained coherent quantum network adversary is not forced to incur negligible per-session disturbance: in our Theorem 2C attack, setting per-qubit per-session rejection probability $r(s)^2 = \frac{1}{(k+1)(2k+1)} = \Theta(k^{-2})$ yields per-session pass probability $\big(1 - \frac{1}{(k+1)(2k+1)}\big)^m = 1 - O(m/k^2) \to 1$ whenever $k = \omega(\sqrt{m})$, while passing **all $k$ sessions jointly AND impersonating session $k+1$** with probability $\big(1 - \frac{1}{2(k+1)}\big)^m \to 1$ as soon as $k = \omega(m)$! Thus, against unrestricted coherent quantum adversaries, BB84-based challenge reuse (both in Protocol 2 and in any BB84-equivalent scheme without re-randomizing the secret) is fundamentally capped at $k = o(m)$ sessions, not arbitrary $\mathrm{poly}(m)$ sessions.

---

## 4. Independent Numerical and Algebraic Verification

All theorems, exact closed-form formulas, explicit quantum circuits, and SDP dual certificates above are independently verified in `verify_all.py` (captured in `verification_output.txt`), including:
1. Exact distribution invariance of ideal Protocol 1 under active classical flips and exact $P_{\mathrm{imp}} = 1$ pre-query desynchronization replay.
2. Exact tightness of Theorem 1C's monogamy bound $\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}$ plus a 5,000-trial stress test over random complex tripartite states (zero violations, max excess $-3.78 \times 10^{-2}$), and exact marginal-fidelity verification for Proposition 1D.
3. Exact end-to-end quantum circuit simulation of Theorem 1F's Zero-Rejection Exponential Amplifier (matching $\frac{2^k}{2^k + 2 - \sqrt{2}}$ to $\le 10^{-14}$ for $k = 1, \dots, 14$ with verified zero rejection in sessions $2, \dots, k$), plus 10,000-trial complex stress tests of both single-step Bures-distance lemmas (zero violations).
4. Exact HEPUF Bell-state collapse and $Y^b$ de-randomization for both $\{|\Phi^+\rangle, |\Psi^-\rangle\}$ and $\{|\Phi^-\rangle, |\Psi^+\rangle\}$, exact $r = 1$ verbatim replay ($P_{\mathrm{imp}} = 1$), and $k = 0$ baseline matching `arXiv:2504.11552` Eq. (24).
5. Full end-to-end HEPUF circuit simulation of Theorem 2C's coherent qutrit attack (Order A) matching $\frac{2k+1}{2k+2}$ to $\le 5 \times 10^{-14}$ across all 4 BB84 states for $k = 1, \dots, 50$; direct $16 \times 16$ PSD verification of the Bellman dual inequalities $Y_j \otimes I - M_{K_{j-1}} \ge 0$ for $k = 1, \dots, 10$ (min eigenvalue $\ge -4.72 \times 10^{-16}$); direct verification of the explicit $k = 2$ Jucys–Murphy dual $Z_2$ and $k = 1, m = 2$ parallel-repetition dual.
6. Full end-to-end HEPUF circuit simulation of Theorem 2D's Pairwise Phase-Kickback Attack (Order B, strictly respecting receipt-before-$b^{(s)}$ delivery) matching $\frac{K}{K+1}$ to $\le 10^{-12}$ for $K = 1, \dots, 50$ ($k = 3, \dots, 101$).

---

## References (All Opened and Verified)

1. S. Goswami, M. Doosti, and E. Kashefi, *Hybrid Authentication Protocols for Advanced Quantum Networks*, `https://arxiv.org/abs/2504.11552` (v2, February 2026; *Quantum Science and Technology*, DOI `10.1088/2058-9565/aea927`).
2. K. Chakraborty, M. Doosti, Y. Shen, and E. Kashefi, *Quantum Lock: A Provable Quantum Communication Advantage*, `https://arxiv.org/abs/2110.09469` (*Quantum* 7, 1014 (2023)).
3. C. Battarbee, S. Goswami, E. Kashefi, and M. Doosti, *Authentication in Quantum Networks*, `https://arxiv.org/abs/2606.30636` (June 2026).
