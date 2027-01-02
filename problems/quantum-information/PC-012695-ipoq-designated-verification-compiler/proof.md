# PC-012695: Impossibility of a General Compiler from Interactive Proofs of Quantumness to Designated Verification

**Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

**Problem Statement Reference:** OpenRSI Physics Commons `PC-12695` (`PC-012695`), *A general compiler from interactive proofs of quantumness to designated verification* (open problem posed in Chia–Fu–Song–Yao, `arXiv:2310.14464`, Section 1.1 & Section 6).

---

## Executive Summary of Results

We answer **PC-12695** in the **negative** across all standard formalizations of designated-verifiable quantum advantage (DVQA), including the exact simulator-dependent formulation of Chia–Fu–Song–Yao (`arXiv:2310.14464`, Definition 6.2) and the verbatim statement of PC-12695:

1. **Core Technical Engine — Exact Hierarchical Generalized Compressed Oracle (Theorem 1):**
   On top of any fixed base classical oracle $\mathcal{F}$ (possibly empty), we construct an inductively defined classical oracle distribution $\mathcal{D}_{\mathcal{F}}$ over hierarchies $\mathcal{S} = \{\mathcal{S}_k\}_{k \ge 64}$ that return i.i.d. computational-basis samples from arbitrary quantum circuits querying $\mathcal{F}$ and lower levels $\mathcal{S}_s$ ($64 \le s \le \lfloor k^{1/3} \rfloor$). By generalizing Zhandry's compressed oracle technique (`eprint 2018/276`) from uniform random functions to arbitrary quantum-circuit-defined non-uniform distributions via level-wise basis conjugation $W_{\le L} = W_{64} W_{65} \cdots W_L$, we prove an **exact** (zero-error!) polynomial-time unitary simulation of any QPT algorithm $M^{\mathcal{F}, \mathcal{S}}$ (making coherent superposition queries across all levels of $\mathcal{S}$ and $\mathcal{F}$) by a QPT algorithm $\widetilde{M}^{\mathcal{F}}$ querying $\mathcal{F}$ alone (making at most $T \cdot T^2 = T^3$ queries to $\mathcal{F}$). Moreover, for any classical PPT interactive prover $P_C^{\mathcal{F}, \mathcal{S}}$, measuring the answer register after each classical query projects the compressed database onto the exact Bayes posterior of $\mathcal{S}$, yielding an **exact** (total variation distance $0$) simulation of classical rewinding across any polynomial number of test runs and challenge branches.

2. **Total Collapse of Non-Interactive Quantum Advantage and All DVQA under $\mathcal{S}$ (Theorem 2):**
   Via McDiarmid's bounded-difference inequality on empirical distributions over $N = 2^k$ seeds with support size $K \le 2^{\lfloor k^{1/3} \rfloor}$ and the Borel–Cantelli lemma, we prove that for every base oracle $\mathcal{F}$, with probability $1$ over $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$:
   - $\mathsf{BQP}^{\mathcal{F}, \mathcal{S}} = \mathsf{BPP}^{\mathcal{F}, \mathcal{S}}$ and $\mathsf{SampBQP}^{\mathcal{F}, \mathcal{S}} = \mathsf{SampBPP}^{\mathcal{F}, \mathcal{S}}$ (even non-uniformly, with total variation error $\le 2 \cdot 2^{-k/3}$);
   - **No DVQA experiment $(\mathsf{Setup}^{\mathcal{F}, \mathcal{S}}, P_{\mathrm{off}}^{\mathcal{F}, \mathcal{S}})$ exists** — simultaneously ruling out **Uniform DVQA** (2-message PoQ), **Signed DVQA** ($|\cdot|$ outside $\mathbb{E}$), and **Literal DVQA** (Definition 6.2 of `arXiv:2310.14464` and verbatim PC-12695, with simulator-dependent $\mathcal{A}$ and $|\cdot|$ inside $\mathbb{E}$), even allowing non-uniform $(\mathsf{Setup}, P_{\mathrm{off}})$ and **computationally unbounded** distinguishers $\mathcal{A}$.

3. **Unconditional Classical Oracle Separation: 4-Message IPoQ $\not\to$ DVQA (Theorem 3 & Corollary 3.1):**
   Combining $\mathcal{S}$ with an explicit elementary classical base oracle $\mathcal{F} = (\mathsf{PK}, H, \mathsf{Inv})$ (a random injective public-key map, independent uniformly random functions $H_{\lambda, k}: \{0,1\}^\lambda \to \{0,1\}^{\lambda-1}$, and a 2-preimage trapdoor inverter $\mathsf{Inv}$), we give a **4-message (2-round) IPoQ** $(P_Q^{\mathcal{F}}, V^{\mathcal{F}})$ using a $3/4$-compensation verification rule, and prove a **completely self-contained** Post-Quantum Adaptive Hardcore Bit (AHCB) theorem ($\Delta \le 30 Q^{3/2} / 2^{\lambda/2}$) via Zhandry's Compressed Standard Oracle (`CStO`) and the BBBV hybrid bound (`quant-ph/9701001`). Combined with an estimator-and-rewinding reduction and Borel–Cantelli, we prove unconditionally that with probability $1$ over $\mathcal{O} = (\mathcal{F}, \mathcal{S})$:
   - $(P_Q^{\mathcal{O}}, V^{\mathcal{O}})$ is a 4-message IPoQ with completeness $\ge \frac{3}{4} + \frac{1}{2e^2} - O(2^{-\lambda/2}) \approx 0.8177$ and soundness $\le \frac{3}{4} + \frac{1}{4e^2} \approx 0.7838$ (gap $\ge \frac{1}{4e^2} \approx 0.0338$, and $O(\lambda)$-round sequential amplification yields completeness $1 - 2^{-\Omega(\lambda)}$ and soundness $2^{-\Omega(\lambda)}$) against every uniform PPT classical prover $P_C^{\mathcal{O}}$;
   - Yet **no DVQA of any kind** exists relative to $\mathcal{O}$.
   - **Corollary 3.1:** *No relativizing (and in particular no black-box) compiler can transform an arbitrary interactive proof of quantumness — even a 4-message (2-round) IPoQ — into a designated-verifiable quantum advantage (DVQA) experiment.*

4. **Barrier Against Even White-Box Compilers for Plain-Model TCF-Based IPoQs (Theorem 4 & Corollary 4.1):**
   Directly addressing the `entry_point` of PC-12695 (*protocols based on trapdoor claw-free functions*), we set $\mathcal{F} = \varnothing$ (using $\mathcal{S}$ alone!) and assume any plain-model post-quantum Noisy Trapdoor Claw-Free Function (NTCF) family with AHCB (e.g., Brakerski–Christiano–Mahadev–Vazirani–Vidick, `arXiv:1804.00640`, under post-quantum LWE). By Theorem 1, **every plain-model post-quantum falsifiable assumption** (including post-quantum LWE, FHE, iO, and OWF) remains intact against QPT algorithms querying $\mathcal{S}$. With probability $1$ over $\mathcal{S}$, Brakerski et al.'s plain-model 4-message TCF-PoQ $(P_Q, V)$ remains sound against all uniform PPT provers $P_C^{\mathcal{S}}$, whereas **no plain-model DVQA** (even constructed completely white-box from the circuit descriptions of $(P_Q, V)$!) can survive classical PPT simulators $\mathsf{Sim}^{\mathcal{S}}$.
   - **Corollary 4.1:** *Even for TCF-based IPoQs, no compiler (not even a white-box / non-black-box compiler) can produce a plain-model DVQA whose soundness reduces via a relativizing (or black-box-in-$\mathsf{Sim}$) proof to any post-quantum falsifiable assumption (such as LWE, FHE, or iO).* This structurally explains why all known TCF-to-DVQA compilers necessarily rely on mechanisms falsified by $\mathcal{S}$: non-relativizing classical knowledge assumptions (`arXiv:2405.15736`), classical-vs-quantum oracle query asymmetry in the ROM (`arXiv:2310.14464`, `arXiv:1911.08101`), or quantumly-broken classical hardness (Factoring / DDH).

---

## 1. Formal Definitions, Quantifier Hierarchy, and Scope

Let $\lambda \in \mathbb{N}$ denote the security parameter. A function $\mu : \mathbb{N} \to \mathbb{R}_{\ge 0}$ is *negligible*, written $\mu(\lambda) = \mathrm{negl}(\lambda)$, if $\mu(\lambda) = o(\lambda^{-c})$ for every constant $c > 0$. We write $\mathsf{PPT}$ for uniform classical probabilistic polynomial-time Turing machines and $\mathsf{QPT}$ for uniform quantum polynomial-time Turing machines (or uniformly generated quantum circuits over the finite universal gate set $\mathcal{G} = \{H, T, \mathrm{CNOT}, I\}$). Relative to a classical oracle $\mathcal{O} : \{0,1\}^* \to \{0,1\}^*$, classical machines query $\mathcal{O}$ on classical strings, while quantum machines query $\mathcal{O}$ coherently via the unitary $\ket{y}\ket{b} \mapsto \ket{y}\ket{b \oplus \mathcal{O}(y)}$.

### 1.1 Interactive Proofs of Quantumness (IPoQ)

Following Definition 6.1 of Chia–Fu–Song–Yao (`arXiv:2310.14464`) and the statement of PC-12695:

**Definition 1.1 (Interactive Proof of Quantumness).**
Relative to an oracle $\mathcal{O}$, an *interactive proof of quantumness* (IPoQ) is an interactive protocol $(P_Q^{\mathcal{O}}, V^{\mathcal{O}})$ with classical communication on common input $1^\lambda$, where $V^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ and $P_Q^{\mathcal{O}} \in \mathsf{QPT}^{\mathcal{O}}$, such that there exists a polynomial $p(\lambda) > 0$ for which every uniform classical prover $P_C^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ satisfies, for all sufficiently large $\lambda$,
$$\Pr\!\left[\langle V^{\mathcal{O}}(1^\lambda), P_Q^{\mathcal{O}}(1^\lambda) \rangle = 1\right] - \Pr\!\left[\langle V^{\mathcal{O}}(1^\lambda), P_C^{\mathcal{O}}(1^\lambda) \rangle = 1\right] \ge \frac{1}{p(\lambda)}.$$
A protocol with $2r$ messages ($r$ messages from $V$ alternating with $r$ messages from $P$) is called an *$r$-round* (or *$2r$-message*) IPoQ.

### 1.2 Designated-Verifiable Quantum Advantage (DVQA) and Quantifier Variants

Following Definition 6.2 of `arXiv:2310.14464` and verbatim PC-12695:

**Definition 1.2 (Designated-Verifiable Quantum Advantage — Three Nested Variants).**
Relative to an oracle $\mathcal{O}$, an *offline designated-verifier experiment* $E = (\mathsf{Setup}^{\mathcal{O}}, P_{\mathrm{off}}^{\mathcal{O}})$ consists of:
- $(\mathsf{pp}, \mathsf{vk}) \gets \mathsf{Setup}^{\mathcal{O}}(1^\lambda)$: a classical $\mathsf{PPT}^{\mathcal{O}}$ setup algorithm outputting public parameters $\mathsf{pp}$ and private verification key $\mathsf{vk}$;
- $z \gets P_{\mathrm{off}}^{\mathcal{O}}(\mathsf{pp})$: a non-interactive $\mathsf{QPT}^{\mathcal{O}}$ algorithm outputting a classical transcript $z$ on input $\mathsf{pp}$.

Let $q(\lambda) = \mathrm{poly}(\lambda)$ be a transcript count, let $\mathbf{z}_{P_{\mathrm{off}}} = (z_1, \dots, z_{q(\lambda)})$ denote $q(\lambda)$ independent runs of $P_{\mathrm{off}}^{\mathcal{O}}(\mathsf{pp})$, and let $\mathbf{z}_{\mathsf{Sim}}$ denote $q(\lambda)$ transcripts produced by a classical $\mathsf{PPT}^{\mathcal{O}}$ simulator $\mathsf{Sim}^{\mathcal{O}}(\mathsf{pp})$ (either jointly or as $q(\lambda)$ i.i.d. runs; our impossibility rules out the stronger *i.i.d.* simulator requirement, hence *a fortiori* joint simulators as well). We distinguish three increasingly strong formalizations:

1. **Literal DVQA** (Definition 6.2 of `arXiv:2310.14464`; verbatim PC-12695): There exist polynomials $q(\lambda), p(\lambda)$ such that for every $\mathsf{Sim}^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$, there exists a classical test $\mathcal{A}^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ with
   $$\mathbb{E}_{(\mathsf{pp}, \mathsf{vk}) \gets \mathsf{Setup}^{\mathcal{O}}(1^\lambda)} \left| \Pr\!\left[\mathcal{A}^{\mathcal{O}}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{P_{\mathrm{off}}}) = 1\right] - \Pr\!\left[\mathcal{A}^{\mathcal{O}}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{\mathsf{Sim}}) = 1\right] \right| \ge \frac{1}{p(\lambda)}$$
   for all sufficiently large $\lambda$.
2. **Signed DVQA**: Same quantifier order ($\forall \mathsf{Sim}\ \exists \mathcal{A}$), but with the absolute value *outside* the expectation over $(\mathsf{pp}, \mathsf{vk})$:
   $$\left| \mathbb{E}_{(\mathsf{pp}, \mathsf{vk})} \Pr\!\left[\mathcal{A}^{\mathcal{O}}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{P_{\mathrm{off}}}) = 1\right] - \mathbb{E}_{(\mathsf{pp}, \mathsf{vk})} \Pr\!\left[\mathcal{A}^{\mathcal{O}}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{\mathsf{Sim}}) = 1\right] \right| \ge \frac{1}{p(\lambda)}.$$
3. **Uniform DVQA (2-message / single-round PoQ)**: A single classical test $\mathcal{A}^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ works universally for all $\mathsf{Sim}^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ ($\exists \mathcal{A}\ \forall \mathsf{Sim}$) with signed gap $\ge 1/p(\lambda)$.

Clearly, by Jensen's inequality on $|\cdot|$,
$$\text{Uniform DVQA} \implies \text{Signed DVQA} \implies \text{Literal DVQA}.$$

**Remark 1.3 (Why `arXiv:2611.05303` Does Not Rule Out Literal DVQA, and Why Our Oracle Does).**
In Goldin–Lombardi–Morimae (`arXiv:2611.05303`), a classical oracle $\mathcal{O}_{\mathrm{GLM}}$ is constructed relative to which $\mathsf{P}^{\mathcal{O}_{\mathrm{GLM}}} = \mathsf{NP}^{\mathcal{O}_{\mathrm{GLM}}}$, $\mathsf{BQP}^{\mathcal{O}_{\mathrm{GLM}}} = \mathsf{PSPACE}^{\mathcal{O}_{\mathrm{GLM}}}$, a polynomial-round public-coin IPoQ exists, and no constant-round PoQ exists (Corollary 4.3 of `arXiv:2611.05303`). While this already rules out relativizing compilers from polynomial-round IPoQ to **Uniform DVQA** (2-message PoQ), it does **not** rule out **Literal DVQA** (nor constant-round IPoQ to DVQA): relative to $\mathcal{O}_{\mathrm{GLM}}$, the salted majority function $h^{\mathcal{O}_{\mathrm{GLM}}} : \{0,1\}^n \to \{0,1\}$ is computable in $\mathsf{BQP}^{\mathcal{O}_{\mathrm{GLM}}}$ (with error $\le 2^{-n}$) yet satisfies $\Pr_x[C^{\mathcal{O}_{\mathrm{GLM}}}(x) = h^{\mathcal{O}_{\mathrm{GLM}}}(x)] \le 1 - \delta$ for every classical circuit $C^{\mathcal{O}_{\mathrm{GLM}}}$ of polynomial size (`arXiv:2611.05303`, Theorem 4.2). Setting $\mathsf{Setup}(1^n) = (x, \bot)$ for uniform $x \gets \{0,1\}^n$, $P_{\mathrm{off}}(x) = h^{\mathcal{O}_{\mathrm{GLM}}}(x)$, $q(n) = 1$, and $\mathcal{A}(x, \bot, P_{\mathrm{off}}, \mathsf{Sim}, z) := z$ yields for *every* classical simulator $\mathsf{Sim}^{\mathcal{O}_{\mathrm{GLM}}}$:
$$\mathbb{E}_x \left| \Pr[\mathcal{A}(x, z_{P_{\mathrm{off}}}) = 1] - \Pr[\mathcal{A}(x, z_{\mathsf{Sim}}) = 1] \right| = \mathbb{E}_x \left| h^{\mathcal{O}_{\mathrm{GLM}}}(x) - \Pr[\mathsf{Sim}^{\mathcal{O}_{\mathrm{GLM}}}(x) = 1] \right| - O(2^{-n}) = \Pr_{x, \mathsf{Sim}}[\mathsf{Sim}(x) \neq h^{\mathcal{O}_{\mathrm{GLM}}}(x)] - O(2^{-n}) \ge \delta - O(2^{-n}).$$
Thus **Literal DVQA exists** relative to $\mathcal{O}_{\mathrm{GLM}}$ (because placing $|\cdot|$ inside $\mathbb{E}_x$ allows $\mathcal{A}$ to flip acceptance semantics per $x$ without computing $h(x)$!). By contrast, our oracle $\mathcal{O} = (\mathcal{F}, \mathcal{S})$ collapses $\mathsf{SampBQP}^{\mathcal{O}} = \mathsf{SampBPP}^{\mathcal{O}}$, eliminating **all three** DVQA variants (including Literal DVQA with computationally unbounded $\mathcal{A}$) while preserving even a **4-message (2-round)** IPoQ.

**Remark 1.4 (Formalization of a "General Compiler" and Why Unconditional Plain-Model Impossibility Cannot Hold Without Ruling Out All DVQA).**
In the plain (unrelativized) model, if *any* standalone DVQA exists (for example, Shor's factoring test assuming factoring is classically hard), then the degenerate constant map that completely ignores its input $(P_Q, V)$ and outputs the factoring DVQA trivially produces a valid DVQA for every input IPoQ. Therefore, the mathematical question *"Given an interactive proof of quantumness, can a general transformation use its prover and verifier algorithms to produce an offline test?"* formally asks for either:
- **(Model A — Relativizing / Black-Box Compiler):** A uniform transformation mapping any IPoQ $(P_Q^{\mathcal{O}}, V^{\mathcal{O}})$ relative to any classical oracle $\mathcal{O}$ into a DVQA $(\mathsf{Setup}^{\mathcal{O}}, P_{\mathrm{off}}^{\mathcal{O}})$ relative to the same oracle $\mathcal{O}$ (in particular, any black-box compiler accessing $(P_Q, V)$ as subroutines); or
- **(Model B — White-Box Compiler with Relativizing Soundness Reduction from Post-Quantum Assumptions):** A possibly non-black-box compiler that takes explicit circuits of a plain-model IPoQ $(P_Q, V)$ (e.g., Brakerski et al.'s TCF-based IPoQ) and outputs a plain-model DVQA $(\mathsf{Setup}, P_{\mathrm{off}})$ whose soundness against classical simulators $\mathsf{Sim}$ is proved by a reduction to a post-quantum falsifiable assumption (such as LWE, FHE, or iO) that relativizes with respect to classical oracles preserving that post-quantum assumption.

Our Theorems 3 and 4 rule out **both** Model A (unconditionally, even for 4-message IPoQs) and Model B (even for TCF-based IPoQs and any post-quantum falsifiable assumption).

---

## 2. The Hierarchical Quantum-Sampling Oracle $\mathcal{S}$ and Exact Compressed Simulation (Theorem 1)

Fix any deterministic classical base oracle $\mathcal{F} : \{0,1\}^* \to \{0,1\}^*$ (which may be empty, $\mathcal{F} = \varnothing$). We define an infinite hierarchy of classical oracles $\mathcal{S} = \{\mathcal{S}_k\}_{k \ge 64}$ inductively on top of $\mathcal{F}$.

### 2.1 Inductive Definition of $\mathcal{D}_{\mathcal{F}}$

Set the minimum level $k_0 := 64$. For each integer $k \ge 64$, set:
$$L_k := \lfloor k^{1/3} \rfloor \ge 4.$$
Define the finite query domain $\mathcal{Y}_k := \{0,1\}^k \times \{0,1\}^k$ (written $y = (c, r)$, where $c \in \{0,1\}^k$ encodes a circuit-input pair $(Q, x)$ and $r \in \{0,1\}^k$ is a random seed). Fix a canonical, deterministic, polynomial-time decoding of $c \in \{0,1\}^k$ into a pair $(Q, x)$ as follows:
- The first $L_k$ bits of $c$ specify the classical input string $x \in \{0,1\}^{L_k}$.
- The remaining $k - L_k$ bits of $c$ specify a sequence of $g(k) := L_k$ gate instructions acting on $w(k) := 3 L_k$ qubits (initialized to $\ket{x}\ket{0^{2 L_k}}$). Each gate instruction specifies:
  - an opcode of $\lceil \log_2(L_k + 5) \rceil$ bits selecting a single- or two-qubit gate from $\mathcal{G} = \{I, H, T, \mathrm{CNOT}\}$, an oracle query gate to $\mathcal{F}$ (acting on the first $2 L_k$ input/output wires), or an oracle query gate to $\mathcal{S}_s$ for some $s \in \{64, \dots, L_k\}$ (acting on the first $2s + L_s \le 3 L_k = w(k)$ wires);
  - up to two wire indices in $\{1, \dots, 3 L_k\}$, requiring at most $2 \lceil \log_2(3 L_k) \rceil$ bits.
  - Thus each gate instruction uses at most $\lceil \log_2(L_k + 5) \rceil + 2 \lceil \log_2(3 L_k) \rceil \le \lceil \log_2 k \rceil + 6$ bits, and the entire specification $(x, Q)$ uses at most $L_k + L_k(\lceil \log_2 k \rceil + 6) = L_k(\lceil \log_2 k \rceil + 7)$ bits. For every integer $k \ge 64$, we have $L_k(\lceil \log_2 k \rceil + 7) < k$ (at $k = 64$, $4 \cdot 13 = 52 < 64$, and $k^{2/3} - (\log_2 k + 8)$ is strictly increasing for $k \ge 64$).
  - Any syntactically out-of-range opcode or wire index decodes deterministically to the identity gate $I$.
- Thus every $c \in \{0,1\}^k$ uniquely specifies a valid unitary quantum circuit $Q_c$ of at most $L_k$ gates acting on $w(k) = 3 L_k$ qubits (initialized to $\ket{x_c}\ket{0^{2 L_k}}$) that queries only $\mathcal{F}$ (on inputs of length $\le 2 L_k$) and $\{\mathcal{S}_s : 64 \le s \le L_k\}$, with its first $L_k$ qubits designated as the output register.

**Inductive Distribution $\mathcal{D}_{\mathcal{F}}$:**
Conditioned on fixed $\mathcal{F}$, sample $\mathcal{S}_{64}, \mathcal{S}_{65}, \dots$ sequentially:
- At level $k \ge 64$, given the already-sampled deterministic functions $\mathcal{S}_{<k} = (\mathcal{S}_{64}, \dots, \mathcal{S}_{k-1})$, for each $y = (c, r) \in \mathcal{Y}_k$, let $D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}$ denote the exact probability distribution over $\{0,1\}^{L_k}$ obtained by running $Q_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}$ on $\ket{x_c}\ket{0^{2 L_k}}$ and measuring its first $L_k$ qubits in the computational basis.
- Independently for every $y = (c, r) \in \mathcal{Y}_k$, sample $\mathcal{S}_k(c, r) \sim D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}$.

Notice that for $64 \le k < 64^3$, we have $L_k < 64$, so circuits at level $k$ make no queries to $\mathcal{S}$ (only to $\mathcal{F}$), providing a well-founded base of the induction.

### 2.2 Exact Hierarchical Generalized Compressed Oracle Simulation

**Theorem 1 (Exact Hierarchical Generalized Compressed Oracle Simulation).**
Fix any base classical oracle $\mathcal{F}$ and any uniform quantum oracle algorithm $M^{\mathcal{F}, \mathcal{S}}$ running in time $T = T(\lambda)$ (hence making at most $T$ oracle queries to $\mathcal{F}$ and to levels $\mathcal{S}_k$ with $64 \le k \le T$). Then there exists a uniform quantum oracle algorithm $\widetilde{M}^{\mathcal{F}}$ (making **zero** queries to $\mathcal{S}$) such that:
1. *(Exactness)* The output distribution (in fact, the entire final reduced density matrix on the algorithm's registers) of $\widetilde{M}^{\mathcal{F}}(x)$ is **identically equal** (trace distance $0$) to the mixture over $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$ of the output of $M^{\mathcal{F}, \mathcal{S}}(x)$.
2. *(Efficiency)* $\widetilde{M}^{\mathcal{F}}$ makes at most $T \cdot T^2 = T^3$ queries to $\mathcal{F}$ (plus $M$'s direct queries to $\mathcal{F}$, at most $T + T^3$) and runs in quantum time $\mathrm{poly}(T)$.
3. *(Exact Classical Rewinding)* If $P_C^{\mathcal{F}, \mathcal{S}}$ is a classical PPT interactive algorithm making $Q_{\mathrm{tot}}$ classical queries to $\mathcal{S}$ (across an arbitrary sequence of independent test executions and rewinding branches on the same fixed oracle $\mathcal{S}$), then modifying $\widetilde{M}^{\mathcal{F}}$ to measure the oracle output register $B$ in the computational basis after every classical query of $P_C$ (while preserving the compressed database state across all branches) reproduces the **exact** joint distribution (total variation distance $0$) of all classical transcripts and rewound responses of $P_C^{\mathcal{F}, \mathcal{S}}$ over $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$, in QPT time $\mathrm{poly}(Q_{\mathrm{tot}}, T)$ and using at most $Q_{\mathrm{tot}} \cdot T^2$ queries to $\mathcal{F}$ (plus $P_C$'s direct queries to $\mathcal{F}$).

#### Proof of Theorem 1

Let $L := T$ be the maximum level of $\mathcal{S}$ queried by $M$. Since $\mathcal{S}_{>L}$ is never queried, it suffices to simulate $\mathcal{S}_{\le L} := (\mathcal{S}_{64}, \dots, \mathcal{S}_L)$.

**Step 1: Full Hierarchical Purification.**
For each level $k \in \{64, \dots, L\}$ and each $y = (c, r) \in \mathcal{Y}_k$, introduce a local quantum register
$$R_y^{(k)} := (O_y^{(k)}, \, E_{y,1}^{(k)}, \, W_y^{(k)})$$
of $d_k := w(k) + L_k = 4 L_k$ qubits, where $O_y^{(k)}$ has $L_k$ qubits (the output register of $Q_c$), $W_y^{(k)}$ has $2 L_k$ qubits (the remaining workspace of $Q_c$), and $E_{y,1}^{(k)}$ has $L_k$ fresh purification qubits. Write $E_y^{(k)} := (E_{y,1}^{(k)}, W_y^{(k)})$, $O^{(k)} := \bigotimes_{y \in \mathcal{Y}_k} O_y^{(k)}$, and $E^{(k)} := \bigotimes_{y \in \mathcal{Y}_k} E_y^{(k)}$.

Given fixed $\mathcal{F}$ and fixed classical lower-level oracle assignments $\mathbf{f}_{<k} = (f_{64}, \dots, f_{k-1})$, define the unitary $U_y^{\mathcal{F}, \mathbf{f}_{<k}}$ on $R_y^{(k)}$ by:
1. Applying $X$ gates to prepare $\ket{x_c}\ket{0^{2 L_k}}$ on $(O_y^{(k)}, W_y^{(k)})$ (leaving $E_{y,1}^{(k)}$ in $\ket{0^{L_k}}$);
2. Executing the unitary circuit $Q_c^{\mathcal{F}, \mathbf{f}_{\le L_k}}$ on $(O_y^{(k)}, W_y^{(k)})$;
3. Applying $\mathsf{CNOT}_{O_y^{(k)} \to E_{y,1}^{(k)}}$ (copying the $L_k$ output bits into $E_{y,1}^{(k)}$).

Then
$$U_y^{\mathcal{F}, \mathbf{f}_{<k}} \ket{0^{d_k}}_{R_y^{(k)}} = \sum_{z \in \{0,1\}^{L_k}} \sqrt{D_c^{\mathcal{F}, \mathbf{f}_{\le L_k}}(z)} \, \ket{z}_{O_y^{(k)}} \otimes \ket{z}_{E_{y,1}^{(k)}} \otimes \ket{\psi_{c, z}^{\mathcal{F}, \mathbf{f}_{<k}}}_{W_y^{(k)}},$$
where each $\ket{\psi_{c, z}^{\mathcal{F}, \mathbf{f}_{<k}}}$ is a unit vector. Now define the level-$k$ preparation unitary on $O^{(<k)} \otimes O^{(k)} \otimes E^{(k)}$:
$$W_k^\dagger := \sum_{\mathbf{f}_{<k}} \ket{\mathbf{f}_{<k}}\bra{\mathbf{f}_{<k}}_{O^{(<k)}} \otimes \left( \bigotimes_{y \in \mathcal{Y}_k} U_y^{\mathcal{F}, \mathbf{f}_{<k}} \right).$$
Because $W_k^\dagger$ is a direct sum of unitaries over the orthogonal projectors $\ket{\mathbf{f}_{<k}}\bra{\mathbf{f}_{<k}}$, $W_k$ is unitary. Define the global purified oracle state:
$$\ket{\Omega^{(L)}} := W_L^\dagger W_{L-1}^\dagger \cdots W_{64}^\dagger \ket{0}_{O^{(\le L)} E^{(\le L)}}.$$

**Lemma 2.1 (Exact Purification of $\mathcal{D}_{\mathcal{F}}$).**
We have $\ket{\Omega^{(L)}} = \sum_{\mathbf{f}_{\le L}} \sqrt{\Pr_{\mathcal{D}_{\mathcal{F}}}[\mathcal{S}_{\le L} = \mathbf{f}_{\le L}]} \, \ket{\mathbf{f}_{\le L}}_{O^{(\le L)}} \ket{\Phi_{\mathbf{f}_{\le L}}}_{E^{(\le L)}}$, where $\{\ket{\Phi_{\mathbf{f}_{\le L}}}\}$ are pairwise orthonormal unit vectors. Consequently,
$$\mathrm{Tr}_{E^{(\le L)}}\!\left(\ket{\Omega^{(L)}}\bra{\Omega^{(L)}}\right) = \sum_{\mathbf{f}_{\le L}} \Pr_{\mathcal{D}_{\mathcal{F}}}[\mathcal{S}_{\le L} = \mathbf{f}_{\le L}] \, \ket{\mathbf{f}_{\le L}}\bra{\mathbf{f}_{\le L}}_{O^{(\le L)}}.$$

*Proof.* By induction on $k = 64, \dots, L$. At step $k$, assume $\ket{\Omega^{(k-1)}} = \sum_{\mathbf{f}_{<k}} \sqrt{\Pr[\mathcal{S}_{<k} = \mathbf{f}_{<k}]} \ket{\mathbf{f}_{<k}}_{O^{(<k)}} \ket{\Phi_{\mathbf{f}_{<k}}}_{E^{(<k)}}$ where $\ket{\Phi_{\mathbf{f}_{<k}}}$ carries $\ket{\mathbf{f}_{<k}}$ as a tensor factor in $E_1^{(<k)}$. Applying $W_k^\dagger$ expands each branch $\mathbf{f}_{<k}$ by $\bigotimes_{y \in \mathcal{Y}_k} U_y^{\mathcal{F}, \mathbf{f}_{<k}} \ket{0^{d_k}}$. Grouping by $f_k = (z_y)_{y \in \mathcal{Y}_k}$ gives amplitude $\sqrt{\Pr[\mathcal{S}_{<k} = \mathbf{f}_{<k}]} \prod_{y \in \mathcal{Y}_k} \sqrt{D_{c_y}^{\mathcal{F}, \mathbf{f}_{\le L_k}}(z_y)} = \sqrt{\Pr[\mathcal{S}_{\le k} = (\mathbf{f}_{<k}, f_k)]}$, while the accompanying environment state $\ket{\Phi_{\mathbf{f}_{<k}, f_k}}$ contains $\ket{\mathbf{f}_{<k}}_{E_1^{(<k)}} \otimes \ket{f_k}_{E_1^{(k)}}$ as a tensor factor, preserving pairwise orthonormality. Tracing out $E^{(\le L)}$ therefore annihilates all off-diagonal terms $\mathbf{f}_{\le L} \neq \mathbf{f}'_{\le L}$. $\square$

By the principle of deferred measurement, running $M^{\mathcal{F}, \mathcal{S}}$ with oracle access to $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$ produces the **exact same** reduced density matrix on $M$'s registers as initializing the oracle register in $\ket{\Omega^{(L)}}$ and answering each level-$k$ query with the standard controlled-XOR unitary
$$U_{\mathrm{query}, k} := \sum_{y \in \mathcal{Y}_k} \ket{y}\bra{y}_A \otimes \mathsf{CNOT}_{O_y^{(k)} \to B}.$$

**Step 2: Basis Conjugation and Recursive Compressed Query Identity.**
Define the global basis-change unitary
$$W_{\le L} := W_{64} W_{65} \cdots W_L.$$
Immediately, $W_{\le L} \ket{\Omega^{(L)}} = \ket{0}_{O^{(\le L)} E^{(\le L)}}$, and $W_{\le L}$ acts exclusively on the oracle registers $(O^{(\le L)}, E^{(\le L)})$, so it commutes with all internal gates of $M$, all queries to $\mathcal{F}$, and all measurements on $M$'s registers.

**Lemma 2.2 (Commutation and Recursive Query Form).**
For every $k \in \{64, \dots, L\}$, let $\widetilde{U}_{\mathrm{query}, k} := W_{\le L} \, U_{\mathrm{query}, k} \, W_{\le L}^\dagger$. Then:
1. For every $j > k$, $W_j U_{\mathrm{query}, k} W_j^\dagger = U_{\mathrm{query}, k}$; hence $\widetilde{U}_{\mathrm{query}, k} = W_{<k} W_k \, U_{\mathrm{query}, k} \, W_k^\dagger W_{<k}^\dagger$, where $W_{<k} := W_{64} \cdots W_{k-1}$.
2. $\widetilde{U}_{\mathrm{query}, k}$ satisfies the exact recursive identity:
   $$\widetilde{U}_{\mathrm{query}, k} = \sum_{y \in \mathcal{Y}_k} \ket{y}\bra{y}_A \otimes \Big( \big(U_y^{\mathcal{F}, \widetilde{\mathcal{S}}_{\le L_k}}\big)^\dagger \cdot \mathsf{CNOT}_{O_y^{(k)} \to B} \cdot U_y^{\mathcal{F}, \widetilde{\mathcal{S}}_{\le L_k}} \Big),$$
   where $U_y^{\mathcal{F}, \widetilde{\mathcal{S}}_{\le L_k}}$ denotes the unitary circuit $U_y$ acting on register $R_y^{(k)}$ with every internal query $U_{\mathrm{query}, s}$ ($64 \le s \le L_k$) replaced by $\widetilde{U}_{\mathrm{query}, s}$.

*Proof.*
For (1), fix $j > k$. By definition, $W_j$ is block-diagonal in the computational basis of $O^{(<j)}$, which includes $O^{(k)}$, and acts non-trivially only on $(O^{(j)}, E^{(j)})$, which is disjoint from the query registers $(A, B)$ and from $O^{(k)}$. Meanwhile $U_{\mathrm{query}, k}$ is diagonal in the computational basis of $O^{(k)}$ and acts only on $(A, B, O^{(k)})$. Therefore $W_j$ and $U_{\mathrm{query}, k}$ commute identically.

For (2), first conjugate $U_{\mathrm{query}, k}$ by $W_k$. For every $y' \neq y$, $U_{y'}^{\mathcal{F}, \mathbf{f}_{<k}}$ cancels with its adjoint because $\mathsf{CNOT}_{O_y^{(k)} \to B}$ acts only on coordinate $y$; thus
$$W_k \, U_{\mathrm{query}, k} \, W_k^\dagger = \sum_{y \in \mathcal{Y}_k} \ket{y}\bra{y}_A \otimes \sum_{\mathbf{f}_{<k}} \ket{\mathbf{f}_{<k}}\bra{\mathbf{f}_{<k}}_{O^{(<k)}} \otimes \Big( (U_y^{\mathcal{F}, \mathbf{f}_{<k}})^\dagger \, \mathsf{CNOT}_{O_y^{(k)} \to B} \, U_y^{\mathcal{F}, \mathbf{f}_{<k}} \Big).$$
Notice that $\sum_{\mathbf{f}_{<k}} \ket{\mathbf{f}_{<k}}\bra{\mathbf{f}_{<k}}_{O^{(<k)}} \otimes U_y^{\mathcal{F}, \mathbf{f}_{<k}}$ is precisely the gate-by-gate product of local gates on $R_y^{(k)}$, direct queries to $\mathcal{F}$, and standard oracle queries $U_{\mathrm{query}, s}$ ($64 \le s \le L_k$). Conjugating this product by $W_{<k}$ commutes past every local gate on $R_y^{(k)}$, past $\mathsf{CNOT}_{O_y^{(k)} \to B}$, and past every query to $\mathcal{F}$, while replacing each internal $U_{\mathrm{query}, s}$ ($s \le L_k < k$) with $W_{<k} U_{\mathrm{query}, s} W_{<k}^\dagger = W_{64} \cdots W_s U_{\mathrm{query}, s} W_s^\dagger \cdots W_{64}^\dagger = \widetilde{U}_{\mathrm{query}, s}$ by part (1). $\square$

**Step 3: Sparse Database Representation and Polynomial Gate Complexity.**
Under conjugation by $W_{\le L}$, the oracle starts in $\bigotimes_{k=64}^L \bigotimes_{y \in \mathcal{Y}_k} \ket{0^{d_k}}_{R_y^{(k)}}$, and each recursive call to $\widetilde{U}_{\mathrm{query}, k}$ modifies at most one coordinate $y \in \mathcal{Y}_k$ (plus coordinates modified by its recursive calls to levels $s \le L_k$).

**Lemma 2.3 (Quadratic Recursive Query Bounds).**
Let $N(k)$ (resp. $F(k)$) denote the worst-case number of total recursive $\widetilde{U}_{\mathrm{query}}$-calls (resp. total queries to $\mathcal{F}$) incurred by a single coherent execution of $\widetilde{U}_{\mathrm{query}, k}$ controlled on a superposition of $y = (c, r) \in \mathcal{Y}_k$. Then for every $k \ge 64$,
$$N(k) \le k^2 \qquad \text{and} \qquad F(k) \le k^2.$$

*Proof.*
To execute $U_y^{\mathcal{F}, \widetilde{\mathcal{S}}_{\le L_k}}$ coherently controlled on $\ket{y}_A = \ket{c, r}_A$, our universal circuit interpreter steps through the $g(k) = L_k$ gate slots of $Q_c$. In each gate slot, it executes (controlled on the decoded opcode of $c$): one universal local gate from $\mathcal{G}$, one controlled query to $\mathcal{F}$, and one controlled call to $\widetilde{U}_{\mathrm{query}, s}$ for each $s \in \{64, \dots, L_k\}$. Since $\widetilde{U}_{\mathrm{query}, k}$ calls both $U_y$ and $U_y^\dagger$, we obtain the recurrences:
$$N(k) = 1 + 2 L_k \sum_{s = 64}^{L_k} N(s), \qquad F(k) = 2 L_k + 2 L_k \sum_{s = 64}^{L_k} F(s).$$
We prove $N(k) \le k^2$ and $F(k) \le k^2$ by strong induction on $k \ge 64$.
- *Base range ($64 \le k < 64^3$):* Here $L_k < 64$, so the sum is empty: $N(k) = 1 \le k^2$ and $F(k) = 2 L_k \le 2 k^{1/3} \le k^2$.
- *Inductive step ($k \ge 64^3$):* Assuming $N(s) \le s^2$ and $F(s) \le s^2$ for all $64 \le s < k$, set $M := L_k = \lfloor k^{1/3} \rfloor \ge 64$. Using the exact sum-of-squares formula $\sum_{s=1}^M s^2 = \frac{M(M+1)(2M+1)}{6} \le \frac{1}{2} M^3 \le \frac{1}{2} k$ (valid for all $M \ge 6$), we obtain:
  $$N(k) \le 1 + 2 k^{1/3} \cdot \frac{1}{2} k = 1 + k^{4/3} \le k^2, \qquad F(k) \le 2 k^{1/3} + 2 k^{1/3} \cdot \frac{1}{2} k = 2 k^{1/3} + k^{4/3} \le k^2,$$
  since $k \ge 64^3 = 262144$. $\square$

For a top-level algorithm $M$ making at most $T$ queries to levels $\le L = T$, the total number of $\widetilde{U}_{\mathrm{query}}$-invocations across the entire execution is at most $M_{\mathrm{cap}} := T \cdot N(T) \le T^3$, and the total number of queries to $\mathcal{F}$ is at most $T + T \cdot F(T) \le T + T^3$.

For each level $k \in \{64, \dots, L\}$, maintain a sparse database register $\mathsf{DB}_k$ storing a lexicographically sorted list $D_k = ((y_1, v_1), \dots, (y_r, v_r))$ of $r \le M_{\mathrm{cap}}$ entries with $y_1 < \dots < y_r \in \mathcal{Y}_k$ and $v_j \in \{0,1\}^{d_k} \setminus \{0^{d_k}\}$ (padded with $M_{\mathrm{cap}} - r$ empty slots $\bot$). Define the canonical embedding isometry $\Pi_k : \mathcal{H}_{\mathsf{DB}_k} \to \bigotimes_{y \in \mathcal{Y}_k} \mathcal{H}_{R_y^{(k)}}$ by setting coordinate $y_j$ to $\ket{v_j}$ and every $y \notin \{y_1, \dots, y_r\}$ to $\ket{0^{d_k}}$, and set $\Pi := \bigotimes_{k=64}^L \Pi_k$.

Because distinct sorted lists with non-zero payloads map to distinct computational basis states, $\Pi$ is an exact isometry ($\Pi^\dagger \Pi = I$) with $\Pi \ket{\varnothing} = \ket{0}_{O^{(\le L)} E^{(\le L)}}$. To implement $\widetilde{U}_{\mathrm{query}, k}^{\mathrm{sparse}}$ on $\ket{y}_A \ket{b}_B \ket{\mathsf{DB}}$ using a fresh $d_k$-qubit scratch register $\mathsf{scratch}_k$ (one per recursion depth $d \in \{0, 1, \dots, \lceil \log_3 \log_3 L \rceil\}$, totaling $O(L \log \log L)$ ancilla qubits):
1. **$\mathsf{Decompress}_k$**: Reversibly locate $y$ in the sorted list $D_k$; if $(y, v) \in D_k$, remove it (shifting subsequent entries left) and swap $v$ into $\mathsf{scratch}_k$; otherwise leave $D_k$ unchanged and $\mathsf{scratch}_k$ in $\ket{0^{d_k}}$.
2. **Coherent Execution**: Execute $U_y^{\mathcal{F}, \widetilde{\mathcal{S}}^{\mathrm{sparse}}_{\le L_k}}$ on $\mathsf{scratch}_k$ (which only touches $\mathsf{DB}_s$ for $s \le L_k < k$, never $\mathsf{DB}_k$!), apply $\mathsf{CNOT}$ from the $O$-subregister of $\mathsf{scratch}_k$ to $B$, and execute $(U_y^{\mathcal{F}, \widetilde{\mathcal{S}}^{\mathrm{sparse}}_{\le L_k}})^\dagger$ on $\mathsf{scratch}_k$.
3. **$\mathsf{Compress}_k = \mathsf{Decompress}_k^\dagger$**: If $\mathsf{scratch}_k$ is in $\ket{0^{d_k}}$, leave $D_k$ unchanged; if in $\ket{v} \neq \ket{0^{d_k}}$, insert $(y, v)$ at its unique sorted position in $D_k$ and clear $\mathsf{scratch}_k$ to $\ket{0^{d_k}}$.

Because each invocation adds at most $1$ entry to $\mathsf{DB}_k$ and total invocations never exceed $M_{\mathrm{cap}}$, no database ever overflows. By strong induction on $k$, $\Pi \, \widetilde{U}_{\mathrm{query}, k}^{\mathrm{sparse}} = \widetilde{U}_{\mathrm{query}, k} \, \Pi$ holds identically on all states reachable within the query budget! Each database $\mathsf{DB}_k$ has size $M_{\mathrm{cap}} (2k + 4 L_k) = O(T^4)$ qubits, so all $L \le T$ databases occupy $O(T^5)$ qubits, each reversible $\mathsf{Decompress}_k / \mathsf{Compress}_k$ takes $O(M_{\mathrm{cap}} \cdot T) = O(T^4)$ elementary gates, and the total gate complexity is $O(M_{\mathrm{cap}} \cdot T^4 \cdot T) = O(T^8) = \mathrm{poly}(T)$. This proves Parts (1) and (2).

**Step 4: Proof of Part (3) (Exact Classical Rewinding).**
Suppose a classical PPT algorithm $P_C^{\mathcal{F}, \mathcal{S}}$ makes a sequence of $Q_{\mathrm{tot}}$ classical queries $(k_1, y_1), \dots, (k_{Q_{\mathrm{tot}}}, y_{Q_{\mathrm{tot}}})$ to $\mathcal{S}$ across arbitrary test runs and rewinding branches (with total database capacity set to $M_{\mathrm{cap}} := Q_{\mathrm{tot}} \cdot T^2$). After simulating query $j$ via $\widetilde{U}_{\mathrm{query}, k_j}^{\mathrm{sparse}}$ on $\ket{y_j}_A \ket{0}_B \ket{\psi_{j-1}}_{\mathsf{DB}}$, the simulator measures register $B$ in the computational basis to obtain $z_j$ and leaves $\mathsf{DB}$ in the normalized post-measurement state $\ket{\psi_j}_{\mathsf{DB}}$.

We verify by induction on $j = 0, 1, \dots, Q_{\mathrm{tot}}$ that for every observed prefix of query-answer pairs $\mathcal{Q}_j = ((k_1, y_1, z_1), \dots, (k_j, y_j, z_j))$ with non-zero probability under $\mathcal{D}_{\mathcal{F}}$:
$$W_{\le L}^\dagger \Pi \ket{\psi_j} = \frac{1}{\sqrt{\Pr_{\mathcal{D}_{\mathcal{F}}}[\mathcal{S}_{\le L} \text{ consistent with } \mathcal{Q}_j]}} \sum_{\mathbf{f}_{\le L} \text{ consistent with } \mathcal{Q}_j} \sqrt{\Pr_{\mathcal{D}_{\mathcal{F}}}[\mathcal{S}_{\le L} = \mathbf{f}_{\le L}]} \, \ket{\mathbf{f}_{\le L}}_{O^{(\le L)}} \ket{\Phi_{\mathbf{f}_{\le L}}}_{E^{(\le L)}}.$$
- For $j = 0$, $W_{\le L}^\dagger \Pi \ket{\varnothing} = \ket{\Omega^{(L)}}$, which holds by Lemma 2.1.
- For step $j - 1 \to j$, because $\Pi$ intertwines $\widetilde{U}_{\mathrm{query}, k_j}^{\mathrm{sparse}}$ with $\widetilde{U}_{\mathrm{query}, k_j} = W_{\le L} U_{\mathrm{query}, k_j} W_{\le L}^\dagger$, applying $I_{AB} \otimes W_{\le L}^\dagger \Pi$ to the pre-measurement state yields:
  $$U_{\mathrm{query}, k_j} \ket{y_j}_A \ket{0}_B \big(W_{\le L}^\dagger \Pi \ket{\psi_{j-1}}\big) = \frac{1}{\sqrt{\Pr[\mathcal{Q}_{j-1}]}} \sum_{\mathbf{f} \text{ cons. } \mathcal{Q}_{j-1}} \sqrt{\Pr[\mathbf{f}]} \, \ket{y_j}_A \ket{f_{k_j}(y_j)}_B \ket{\mathbf{f}}_O \ket{\Phi_{\mathbf{f}}}_E.$$
  Since $I_A \otimes \ket{z_j}\bra{z_j}_B$ commutes with $I_{AB} \otimes W_{\le L}^\dagger \Pi$ and $\{\ket{\Phi_{\mathbf{f}}}\}$ are orthonormal, outcome $z_j$ occurs with probability **exactly** $\Pr_{\mathcal{D}_{\mathcal{F}}}[\mathcal{S}_{k_j}(y_j) = z_j \mid \mathcal{Q}_{j-1}]$, and the post-measurement state $\ket{\psi_j}$ satisfies the inductive invariant for $\mathcal{Q}_j$!

Multiplying conditional probabilities over $j = 1, \dots, Q_{\mathrm{tot}}$ shows that for every fixed classical random tape of $P_C$, every execution trace (across all test runs and rewinding branches on the same fixed oracle $\mathcal{S}$) occurs with the **exact** probability under $\mathcal{D}_{\mathcal{F}}$. This completes the proof of Theorem 1. $\square$

---

## 3. Complete Collapse of Non-Interactive Quantum Advantage and All DVQA (Theorem 2)

**Theorem 2 (Universal Classical Simulation of Non-Interactive QPT Sampling & Impossibility of All DVQA).**
For every deterministic classical base oracle $\mathcal{F}$, with probability $1$ over $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$:
1. For all sufficiently large $k \ge 64$ and **every** encoded pair $c = (Q_c, x_c) \in \{0,1\}^k$, letting $\widehat{D}_c$ denote the uniform empirical distribution of $\mathcal{S}_k(c, r)$ over $r \gets \{0,1\}^k$,
   $$\mathsf{TV}\!\left(\widehat{D}_c, \; D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}\right) \le 2 \cdot 2^{-k/3}.$$
2. Consequently, $\mathsf{BQP}^{\mathcal{F}, \mathcal{S}} = \mathsf{BPP}^{\mathcal{F}, \mathcal{S}}$ and $\mathsf{SampBQP}^{\mathcal{F}, \mathcal{S}} = \mathsf{SampBPP}^{\mathcal{F}, \mathcal{S}}$ (in fact, even non-uniformly: $\mathsf{SampBQP}^{\mathcal{F}, \mathcal{S}}/\mathsf{poly} = \mathsf{SampBPP}^{\mathcal{F}, \mathcal{S}}/\mathsf{poly}$ with exponentially small TV error).
3. **No DVQA experiment** $(\mathsf{Setup}^{\mathcal{F}, \mathcal{S}}, P_{\mathrm{off}}^{\mathcal{F}, \mathcal{S}})$ exists relative to $(\mathcal{F}, \mathcal{S})$ — not in the Uniform, Signed, or Literal sense (Definition 1.2) — even if $(\mathsf{Setup}, P_{\mathrm{off}})$ are non-uniform polynomial-size oracle circuits and the test $\mathcal{A}$ is **computationally unbounded**.

#### Proof of Theorem 2

**Part (1): Empirical TV Concentration and Borel–Cantelli.**
Fix any $k \ge 64$, condition on any realization of $\mathcal{S}_{<k}$, and fix any $c \in \{0,1\}^k$. Write $D := D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}$ on $\{0,1\}^{L_k}$ (support size $K := 2^{L_k} \le 2^{k^{1/3}}$), and let $Z_r := \mathcal{S}_k(c, r)$ for $r \in \{0,1\}^k$ ($N := 2^k$ independent draws from $D$). Let $N_z := |\{r \in \{0,1\}^k : Z_r = z\}|$, so $\widehat{D}(z) = N_z / N$ and $\mathsf{TV}(\widehat{D}, D) = \frac{1}{2} \sum_{z \in \{0,1\}^{L_k}} |N_z / N - D(z)|$.

First bound the expectation via Jensen's and Cauchy–Schwarz inequalities:
$$\mathbb{E}[\mathsf{TV}(\widehat{D}, D)] = \frac{1}{2} \sum_z \mathbb{E}\!\left|\frac{N_z}{N} - D(z)\right| \le \frac{1}{2} \sum_z \sqrt{\mathrm{Var}\!\left(\frac{N_z}{N}\right)} = \frac{1}{2} \sum_z \sqrt{\frac{D(z)(1 - D(z))}{N}} \le \frac{1}{2\sqrt{N}} \sqrt{K \sum_z D(z)} = \frac{1}{2} \sqrt{\frac{K}{N}}.$$
Since $K \le 2^{k^{1/3}}$, $N = 2^k$, and $k^{1/3} \le k/3$ for all $k \ge 64$, we have
$$\mathbb{E}[\mathsf{TV}(\widehat{D}, D)] \le \frac{1}{2} \, 2^{(k^{1/3} - k)/2} \le \frac{1}{2} \, 2^{-k/3} < 2^{-k/3}.$$

Next, view $f(Z_1, \dots, Z_N) := \mathsf{TV}(\widehat{D}, D)$ as a function of the $N$ independent random variables $(Z_r)_{r \in \{0,1\}^k}$. Changing a single sample $Z_{r_0}$ from $z_1$ to $z_2$ changes $N_{z_1}/N$ by $-1/N$ and $N_{z_2}/N$ by $+1/N$, so $|f(Z) - f(Z')| \le \frac{1}{2}(1/N + 1/N) = 1/N$. By McDiarmid's bounded-difference inequality with $\delta := 2^{-k/3}$:
$$\Pr_{\mathcal{S}_k \mid \mathcal{S}_{<k}}\!\left[\mathsf{TV}(\widehat{D}_c, D) > 2 \cdot 2^{-k/3}\right] \le \Pr\!\left[f - \mathbb{E}[f] > 2^{-k/3}\right] \le \exp\!\left(-\frac{2 \cdot (2^{-k/3})^2}{N \cdot (1/N)^2}\right) = \exp\!\left(-2 \cdot 2^{k/3}\right).$$
Taking the union bound over all $2^k$ strings $c \in \{0,1\}^k$ and averaging over $\mathcal{S}_{<k}$ yields:
$$\Pr_{\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}}\!\left[\exists c \in \{0,1\}^k : \mathsf{TV}(\widehat{D}_c, D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}) > 2 \cdot 2^{-k/3}\right] \le 2^k \exp\!\left(-2 \cdot 2^{k/3}\right).$$
Since $\sum_{k=64}^{\infty} 2^k \exp(-2 \cdot 2^{k/3}) < \infty$ (in fact the $k = 64$ term is already $< 10^{-1000000}$), the Borel–Cantelli lemma proves that with probability $1$ over $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$, there exists $k^*(\mathcal{S})$ such that $\mathsf{TV}(\widehat{D}_c, D_c^{\mathcal{F}, \mathcal{S}_{\le L_k}}) \le 2 \cdot 2^{-k/3}$ holds for **all** $k \ge k^*(\mathcal{S})$ and **all** $c \in \{0,1\}^k$.

**Parts (2) and (3): Classical Simulation of Every Non-Interactive QPT Algorithm and Elimination of All DVQA.**
Fix any oracle $\mathcal{S}$ in this probability-$1$ event. Let $P_{\mathrm{off}}^{\mathcal{F}, \mathcal{S}}(\mathsf{pp})$ be any (possibly non-uniform) polynomial-time quantum algorithm running in time $p(\lambda)$ (so its circuit has at most $p(\lambda)$ gates, at most $p(\lambda)$ qubits, input length $|\mathsf{pp}| \le p(\lambda)$, output length $\le p(\lambda)$, and queries only $\mathcal{F}$ and levels $\le p(\lambda)$). Define the polynomial level
$$t(\lambda) := \max\!\left((p(\lambda) + 1)^3, \; 64\right) = \mathrm{poly}(\lambda).$$
Then $L_{t(\lambda)} = \lfloor t(\lambda)^{1/3} \rfloor \ge p(\lambda) + 1 > p(\lambda)$, so for every $\mathsf{pp} \in \{0,1\}^{\le p(\lambda)}$, the circuit-input pair $(P_{\mathrm{off}}, \mathsf{pp})$ encodes cleanly as a string $c_{\mathsf{pp}} \in \{0,1\}^{t(\lambda)}$ at level $t(\lambda)$!

Now define the classical PPT (i.i.d.) simulator $\mathsf{Sim}^{\mathcal{F}, \mathcal{S}}(\mathsf{pp})$:
- For each $i = 1, \dots, q(\lambda)$ independently, sample a uniformly random seed $r_i \gets \{0,1\}^{t(\lambda)}$ and output $z_i := \mathcal{S}_{t(\lambda)}(c_{\mathsf{pp}}, r_i)$ (truncated to the output length of $P_{\mathrm{off}}$).

Clearly $\mathsf{Sim}^{\mathcal{F}, \mathcal{S}}$ runs in classical time $\mathrm{poly}(\lambda)$ (it is uniform whenever $P_{\mathrm{off}}$ is uniform, and uses the same advice circuit whenever $P_{\mathrm{off}}$ is non-uniform). For all sufficiently large $\lambda$ (so $t(\lambda) \ge k^*(\mathcal{S})$) and **every** fixed $\mathsf{pp}$, each sample $z_i$ is drawn independently from $\widehat{D}_{c_{\mathsf{pp}}}$, so by subadditivity of total variation distance for product distributions:
$$\mathsf{TV}\!\left(\mathbf{z}_{P_{\mathrm{off}}}, \; \mathbf{z}_{\mathsf{Sim}} \;\middle|\; \mathsf{pp}\right) \le q(\lambda) \cdot \mathsf{TV}\!\left(\widehat{D}_{c_{\mathsf{pp}}}, \; D_{c_{\mathsf{pp}}}^{\mathcal{F}, \mathcal{S}_{\le L_{t(\lambda)}}}\right) \le 2 q(\lambda) \cdot 2^{-t(\lambda)/3} = \mathrm{negl}(\lambda).$$
Crucially, because $P_{\mathrm{off}}$ and $\mathsf{Sim}$ receive only $\mathsf{pp}$ (never $\mathsf{vk}$), both $\mathbf{z}_{P_{\mathrm{off}}}$ and $\mathbf{z}_{\mathsf{Sim}}$ are conditionally independent of $\mathsf{vk}$ given $\mathsf{pp}$. Hence for **every** pair $(\mathsf{pp}, \mathsf{vk})$ in the support of $\mathsf{Setup}^{\mathcal{F}, \mathcal{S}}(1^\lambda)$ and **every** (even computationally unbounded!) distinguisher $\mathcal{A}$:
$$\left| \Pr\!\left[\mathcal{A}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{P_{\mathrm{off}}}) = 1\right] - \Pr\!\left[\mathcal{A}(\mathsf{pp}, \mathsf{vk}, P_{\mathrm{off}}, \mathsf{Sim}, \mathbf{z}_{\mathsf{Sim}}) = 1\right] \right| \le \mathsf{TV}\!\left(\mathbf{z}_{P_{\mathrm{off}}}, \; \mathbf{z}_{\mathsf{Sim}} \;\middle|\; \mathsf{pp}\right) \le 2 q(\lambda) \cdot 2^{-t(\lambda)/3}.$$
Taking the expectation over $(\mathsf{pp}, \mathsf{vk}) \gets \mathsf{Setup}^{\mathcal{F}, \mathcal{S}}(1^\lambda)$ preserves the exact same negligible upper bound $\le 2 q(\lambda) \cdot 2^{-t(\lambda)/3} = \mathrm{negl}(\lambda)$ — ruling out **Literal DVQA**, and *a fortiori* Signed DVQA and Uniform DVQA. Applying the same simulator with $q(\lambda) = 1$ to arbitrary $\mathsf{BQP}^{\mathcal{F}, \mathcal{S}}$ decision and $\mathsf{SampBQP}^{\mathcal{F}, \mathcal{S}}$ sampling problems proves Part (2). $\square$

---

## 4. Unconditional Classical Oracle Separation: 4-Message IPoQ $\not\to$ DVQA (Theorem 3)

We now construct an explicit, elementary classical base oracle $\mathcal{F}$ and a 4-message (2-round) interactive protocol $(P_Q^{\mathcal{F}}, V^{\mathcal{F}})$ whose soundness survives $\mathcal{S}$ unconditionally.

### 4.1 The Base Oracle $\mathcal{F}$ and the 3/4-Compensation 4-Message IPoQ

Sample the classical oracle $\mathcal{F} = \{\mathsf{PK}_\lambda, H_\lambda, \mathsf{Inv}_\lambda\}_{\lambda \ge 3}$ independently across all $\lambda \ge 3$:
1. **Public-Key Injection:** $\mathsf{PK}_\lambda : \{0,1\}^{2\lambda} \to \{0,1\}^{4\lambda}$ is a uniformly random injective map (mapping trapdoor $t \in \{0,1\}^{2\lambda}$ to public key $k = \mathsf{PK}_\lambda(t) \in \{0,1\}^{4\lambda}$).
2. **Keyed Random Functions:** For each $k \in \{0,1\}^{4\lambda}$, $H_{\lambda, k} : \{0,1\}^\lambda \to \{0,1\}^{\lambda - 1}$ is an independent uniformly random function (range size $M := 2^{\lambda - 1} \ge 4$).
3. **2-Preimage Trapdoor Inverter:** $\mathsf{Inv}_\lambda : \{0,1\}^{2\lambda} \times \{0,1\}^{\lambda - 1} \to (\{0,1\}^\lambda \times \{0,1\}^\lambda) \cup \{\bot\}$ is defined by:
   $$\mathsf{Inv}_\lambda(t, y) := \begin{cases} (x_0, x_1) & \text{if } H_{\lambda, \mathsf{PK}_\lambda(t)}^{-1}(y) = \{x_0, x_1\} \text{ with } x_0 < x_1, \\ \bot & \text{otherwise (i.e., } |H_{\lambda, \mathsf{PK}_\lambda(t)}^{-1}(y)| \neq 2\text{).} \end{cases}$$

**Protocol $\Pi_{\mathrm{4msg}}^{\mathcal{F}} = (P_Q^{\mathcal{F}}, V^{\mathcal{F}})$ (4 Messages / 2 Rounds):**
1. **Message 1 ($V \to P$):** $V^{\mathcal{F}}(1^\lambda)$ samples a uniformly random trapdoor $t \gets \{0,1\}^{2\lambda}$, computes $k := \mathsf{PK}_\lambda(t)$, and sends $k$.
2. **Message 2 ($P \to V$):** The honest quantum prover $P_Q^{\mathcal{F}}(1^\lambda, k)$ prepares the uniform superposition
   $$\frac{1}{\sqrt{2^\lambda}} \sum_{x \in \{0,1\}^\lambda} \ket{x}\ket{H_{\lambda, k}(x)}$$
   using one quantum query to $H_{\lambda, k}$, measures the second register in the computational basis to obtain $y \in \{0,1\}^{\lambda - 1}$, retains the collapsed first register, and sends $y$ to $V$.
3. **Message 3 ($V \to P$):** $V^{\mathcal{F}}$ samples a uniformly random challenge bit $c \gets \{0,1\}$ and sends $c$.
4. **Message 4 ($P \to V$):**
   - If $c = 0$: $P_Q^{\mathcal{F}}$ measures its first register in the computational basis to obtain $a_0 \in \{0,1\}^\lambda$ and sends $a_0$.
   - If $c = 1$: $P_Q^{\mathcal{F}}$ applies $H^{\otimes \lambda}$ to its first register, measures in the computational basis to obtain $a_1 = d \in \{0,1\}^\lambda$, and sends $d$.
5. **Verification (3/4-Compensation Rule):** $V^{\mathcal{F}}$ queries $S := \mathsf{Inv}_\lambda(t, y)$.
   - **Case 1 ($S = (x_0, x_1) \neq \bot$, i.e. $|H_{\lambda, k}^{-1}(y)| = 2$):**
     - If $c = 0$: accept iff $a_0 \in \{x_0, x_1\}$ (equivalently, $H_{\lambda, k}(a_0) = y$).
     - If $c = 1$: accept iff $d \neq 0^\lambda$ and $d \cdot (x_0 \oplus x_1) = 0 \pmod 2$.
   - **Case 2 ($S = \bot$, i.e. $|H_{\lambda, k}^{-1}(y)| \neq 2$):**
     - Ignore $a_c$ and accept with probability **exactly $3/4$** (using two fresh internal coins).

*Remark on why the 3/4-compensation rule is decisive:* For any prover whose Round-2 message $y$ has $|H_{\lambda, k}^{-1}(y)| = 2$ with arbitrary probability $p_{\mathrm{two}} \in [0, 1]$, Case 2 contributes $\frac{3}{4}(1 - p_{\mathrm{two}})$ while Case 1 is upper-bounded by $\frac{3}{4} p_{\mathrm{two}} + \mathrm{negl}$ via Post-Quantum AHCB, causing $p_{\mathrm{two}}$ to **cancel identically** in the soundness bound without needing any separate upper bound on how often an adversary can find $2$-preimage images $y$! Meanwhile, for the honest prover $P_Q^{\mathcal{F}}$, Case 1 contributes $p_{\mathrm{two}}^{\mathrm{honest}} \approx 2 e^{-2}$ instead of $\frac{3}{4} p_{\mathrm{two}}^{\mathrm{honest}}$, yielding a clean constant completeness–soundness gap of $\frac{1}{4} \cdot 2 e^{-2} = \frac{1}{2 e^2} \approx 0.0677$.

### 4.2 Honest Completeness for Fixed $\mathcal{F}$

**Lemma 4.1 (Completeness).**
With probability $1$ over $\mathcal{F}$, for all sufficiently large $\lambda$,
$$\Pr\!\left[\langle V^{\mathcal{F}}(1^\lambda), P_Q^{\mathcal{F}}(1^\lambda) \rangle = 1\right] \ge \frac{3}{4} + \frac{1}{2 e^2} - 2^{-\lambda/3}.$$

*Proof.*
For a fixed $k = \mathsf{PK}_\lambda(t)$, let $p_Q(k) \in [3/4, 1]$ be $P_Q^{\mathcal{F}}$'s acceptance probability on $k$. When $P_Q$ measures $y$, the probability that $|H_{\lambda, k}^{-1}(y)| = 2$ averaged over $H_{\lambda, k}$ equals the probability that a uniformly random $x_0 \in \{0,1\}^\lambda$ has exactly one other input $x_1 \neq x_0$ mapping to $H_{\lambda, k}(x_0)$:
$$p_{\mathrm{two}}^{\mathrm{honest}}(\lambda) = \frac{2^\lambda - 1}{2^{\lambda - 1}} \left(1 - \frac{1}{2^{\lambda - 1}}\right)^{2^\lambda - 2} = 2 e^{-2} - O(2^{-\lambda}).$$
Conditioned on $H_{\lambda, k}^{-1}(y) = \{x_0, x_1\}$ ($x_0 \neq x_1$), the prover's first register is $\frac{1}{\sqrt{2}}(\ket{x_0} + \ket{x_1})$. Measuring in the computational basis ($c = 0$) returns $x \in \{x_0, x_1\}$ with probability $1$. Applying $H^{\otimes \lambda}$ yields
$$\frac{1}{\sqrt{2 \cdot 2^\lambda}} \sum_{d \in \{0,1\}^\lambda} \left((-1)^{d \cdot x_0} + (-1)^{d \cdot x_1}\right) \ket{d} = \frac{1}{\sqrt{2^{\lambda - 1}}} \sum_{d : \, d \cdot (x_0 \oplus x_1) = 0} (-1)^{d \cdot x_0} \ket{d},$$
so measuring in the Hadamard basis ($c = 1$) returns a uniformly random $d$ satisfying $d \cdot (x_0 \oplus x_1) = 0$, which is nonzero with probability $1 - 2^{-\lambda + 1}$. Thus
$$\mathbb{E}_{H_{\lambda, k}}[p_Q(k)] = \frac{3}{4}(1 - p_{\mathrm{two}}^{\mathrm{honest}}(\lambda)) + p_{\mathrm{two}}^{\mathrm{honest}}(\lambda)(1 - 2^{-\lambda}) = \frac{3}{4} + \frac{1}{2 e^2} - O(2^{-\lambda}).$$
Because $\mathsf{PK}_\lambda$ is injective, the $2^{2\lambda}$ random variables $\{p_Q(\mathsf{PK}_\lambda(t))\}_{t \in \{0,1\}^{2\lambda}}$ are i.i.d. in $[0,1]$. By Hoeffding's inequality,
$$\Pr_{\mathcal{F}}\!\left[\left|\frac{1}{2^{2\lambda}} \sum_{t \in \{0,1\}^{2\lambda}} p_Q(\mathsf{PK}_\lambda(t)) - \mathbb{E}[p_Q]\right| > 2^{-\lambda/2}\right] \le 2 \exp\!\left(-2 \cdot 2^{2\lambda} \cdot 2^{-\lambda}\right) = 2 \exp(-2 \cdot 2^\lambda).$$
Summing over $\lambda \ge 3$ converges doubly exponentially, so Borel–Cantelli completes the proof. $\square$

### 4.3 Self-Contained Post-Quantum AHCB Proof for $\mathcal{F}$

We now prove unconditionally that no $Q$-query quantum algorithm $\mathcal{B}^{\mathcal{F}}(k^*)$ can break the Adaptive Hardcore Bit property of $H_{\lambda, k^*}$.

**Lemma 4.2 (Self-Contained `CStO` Collision Bound, following Zhandry `eprint 2018/276`).**
Let $H : \{0,1\}^\lambda \to \{0,1\}^{\lambda - 1}$ ($M := 2^{\lambda - 1} \ge 4$) be a uniformly random function. In Zhandry's Compressed Standard Oracle (`CStO`), each coordinate $u \in \{0,1\}^\lambda$ lives in $\mathcal{H}_u = \mathrm{span}\{\ket{\bot}, \ket{y} : y \in \{0,1\}^{\lambda-1}\} \cong \mathbb{C}^{M+1}$ with local Householder involution $V_u := I - 2\ket{w_u}\bra{w_u}$, where $\ket{w_u} := \frac{\ket{\bot} - \ket{+}}{\sqrt{2}}$ and $\ket{+} := \frac{1}{\sqrt{M}}\sum_{y \in \{0,1\}^{\lambda-1}} \ket{y}$. Write $\mathrm{Decomp} := \bigotimes_{u \in \{0,1\}^\lambda} V_u$, and let $\ket{\Psi_Q}$ be the compressed joint state after $Q$ queries (each applying $O_{\mathrm{CStO}} = \sum_{x, w} \ket{x, w}\bra{x, w} \otimes V_x Z_w V_x$, where $Z_w \ket{y} = (-1)^{w \cdot y}\ket{y}$ and $Z_w \ket{\bot} = \ket{\bot}$). Let $\Pi_{\mathrm{coll}}$ project onto compressed databases $D$ containing at least one collision ($\exists u_1 \neq u_2 \in \mathrm{Dom}(D)$ with $D(u_1) = D(u_2)$). Then:
$$\|\Pi_{\mathrm{coll}} \ket{\Psi_Q}\| \le 3 \frac{Q^{3/2}}{\sqrt{M}}.$$

*Proof.*
First verify the explicit action of $V_x Z_w V_x$ for $w \neq 0$ (for $w = 0$, $V_x Z_0 V_x = I$):
- On $\ket{\bot}$: $V_x Z_w V_x \ket{\bot} = V_x (Z_w \ket{+}) = Z_w \ket{+}$, since $\langle + | Z_w | + \rangle = \frac{1}{M}\sum_y (-1)^{w \cdot y} = 0$ and $\langle \bot | Z_w | + \rangle = 0$.
- On $\ket{y}$ ($y \in \{0,1\}^{\lambda-1}$): since $V_x \ket{y} = \ket{y} - \frac{1}{\sqrt{M}}\ket{+} + \frac{1}{\sqrt{M}}\ket{\bot}$, applying $Z_w$ and then $V_x$ yields:
  $$V_x Z_w V_x \ket{y} = (-1)^{w \cdot y} \ket{y} + \frac{(-1)^{w \cdot y}}{\sqrt{M}}\ket{\bot} + \frac{1 - (-1)^{w \cdot y}}{\sqrt{M}}\ket{+} - \frac{1}{\sqrt{M}} Z_w \ket{+}.$$

Now bound the one-query transition $\|\Pi_{\mathrm{coll}} O_{\mathrm{CStO}} (I - \Pi_{\mathrm{coll}}) \ket{\Psi_{q-1}}\|$ at step $q \in \{1, \dots, Q\}$. Since $O_{\mathrm{CStO}}$ is block-diagonal in $(x, w, D_{\neq x})$ and every database in $\ket{\Psi_{q-1}}$ has $|\mathrm{Dom}(D)| \le q - 1$, fix any $(x, w, D_{\neq x})$ with $w \neq 0$ and collision-free $D_{\neq x}$, and let $S := \mathrm{Im}(D_{\neq x})$ (so $|S| \le q - 1$). In $(I - \Pi_{\mathrm{coll}})\ket{\Psi_{q-1}}$, coordinate $x$ has vector $\ket{v} = \alpha_\bot \ket{\bot} + \sum_{y \notin S} \alpha_y \ket{y}$ (with $\|\ket{v_{\neq \bot}}\|^2 := \sum_{y \notin S} |\alpha_y|^2$ and $\|\ket{v}\|^2 = |\alpha_\bot|^2 + \|\ket{v_{\neq \bot}}\|^2$). Entering $\Pi_{\mathrm{coll}}$ means landing in $\Pi_S := \sum_{z \in S} \ket{z}\bra{z}$:
1. $\|\Pi_S V_x Z_w V_x (\alpha_\bot \ket{\bot})\| = |\alpha_\bot| \cdot \|\Pi_S Z_w \ket{+}\| = |\alpha_\bot| \sqrt{|S|/M}$.
2. Since $\Pi_S \ket{y} = 0$ for $y \notin S$ and $\Pi_S \ket{\bot} = 0$:
   $$\Pi_S V_x Z_w V_x \!\left(\sum_{y \notin S} \alpha_y \ket{y}\right) = \left(\frac{1}{\sqrt{M}}\sum_{y \notin S} \alpha_y (1 - (-1)^{w \cdot y})\right)\Pi_S \ket{+} - \left(\frac{1}{\sqrt{M}}\sum_{y \notin S} \alpha_y\right)\Pi_S Z_w \ket{+}.$$
   By Cauchy–Schwarz, $\left|\frac{1}{\sqrt{M}}\sum_{y \notin S} \alpha_y (1 - (-1)^{w\cdot y})\right| \le 2 \|\ket{v_{\neq \bot}}\|$ and $\left|\frac{1}{\sqrt{M}}\sum_{y \notin S} \alpha_y\right| \le \|\ket{v_{\neq \bot}}\|$, while $\|\Pi_S \ket{+}\| = \|\Pi_S Z_w \ket{+}\| = \sqrt{|S|/M}$, giving norm at most $3\sqrt{|S|/M} \|\ket{v_{\neq \bot}}\|$.
3. Combining (1) and (2) by Cauchy–Schwarz ($|\alpha_\bot| + 3 \|\ket{v_{\neq \bot}}\| \le \sqrt{10} \|\ket{v}\|$) gives $\|\Pi_S V_x Z_w V_x \ket{v}\| \le \sqrt{10(q-1)/M} \|\ket{v}\|$. Summing squares over all orthogonal blocks $(x, w, D_{\neq x})$ yields $\|\Pi_{\mathrm{coll}} O_{\mathrm{CStO}} (I - \Pi_{\mathrm{coll}})\ket{\Psi_{q-1}}\| \le \sqrt{10(q-1)/M}$.

Since $\Pi_{\mathrm{coll}} \ket{\Psi_0} = 0$ and internal algorithm unitaries commute with $\Pi_{\mathrm{coll}}$, the triangle inequality over $q = 1, \dots, Q$ gives:
$$\|\Pi_{\mathrm{coll}} \ket{\Psi_Q}\| \le \sum_{q=1}^{Q} \sqrt{\frac{10(q-1)}{M}} \le \sqrt{\frac{10}{M}} \int_0^Q \sqrt{t}\, dt = \frac{2\sqrt{10}}{3} \frac{Q^{3/2}}{\sqrt{M}} < 3 \frac{Q^{3/2}}{\sqrt{M}}. \quad \square$$

**Lemma 4.3 (Post-Quantum AHCB for a Single Random Function).**
Let $H : \{0,1\}^\lambda \to \{0,1\}^{\lambda - 1}$ ($M := 2^{\lambda - 1} \ge 4$) be uniformly random, and let $\mathcal{B}^H$ be any $Q$-query quantum algorithm ($Q \ge 1$) outputting $(x, d) \in \{0,1\}^\lambda \times \{0,1\}^\lambda$. Define the signed AHCB bias:
$$\Delta(\mathcal{B}) := \left| \Pr_{H, \mathcal{B}}\!\left[d \neq 0^\lambda \land |H^{-1}(H(x))| = 2 \land d \cdot (x \oplus x') = 0\right] - \Pr_{H, \mathcal{B}}\!\left[d \neq 0^\lambda \land |H^{-1}(H(x))| = 2 \land d \cdot (x \oplus x') = 1\right] \right|,$$
where $x'$ denotes the unique partner in $H^{-1}(H(x)) \setminus \{x\}$. Then
$$\Delta(\mathcal{B}) \le 18 \frac{Q^{3/2}}{\sqrt{M}}.$$

*Proof.*
If $Q \ge M$, then $18 Q^{3/2}/\sqrt{M} \ge 18 M \ge 72 > 1 \ge \Delta(\mathcal{B})$, so assume $1 \le Q < M$. Run $\mathcal{B}$ for $Q$ queries against `CStO` to obtain $\ket{\Psi_Q}$, whose uncompressed state is $\ket{\Psi_{\mathrm{real}}} = \mathrm{Decomp} \ket{\Psi_Q}$. Note that $\Delta(\mathcal{B}) = |\bra{\Psi_{\mathrm{real}}} M_{\mathrm{sign}} \ket{\Psi_{\mathrm{real}}}|$, where $M_{\mathrm{sign}}$ is diagonal in $(x, d, H)$ with eigenvalues $\pm 1$ when $d \neq 0^\lambda$ and $|H^{-1}(H(x))| = 2$, and $0$ otherwise ($\|M_{\mathrm{sign}}\| \le 1$).

Decompress only the output coordinate $x$ via $V_{\mathrm{out}} := \sum_x \ket{x}\bra{x} \otimes V_x$, obtaining $\ket{\widetilde{\Psi}_Q} := V_{\mathrm{out}} \ket{\Psi_Q}$, so $\ket{\Psi_{\mathrm{real}}} = \mathrm{Decomp}_{\neq x} \ket{\widetilde{\Psi}_Q}$ where $\mathrm{Decomp}_{\neq x} := \sum_x \ket{x}\bra{x} \otimes \bigotimes_{u \neq x} V_u$. Because $\ket{\Psi_{\mathrm{real}}}$ has zero amplitude on $\ket{\bot}$ at coordinate $x$ and $\mathrm{Decomp}_{\neq x}$ does not act on coordinate $x$, coordinate $x$ of $\ket{\widetilde{\Psi}_Q}$ is supported purely on $\{0,1\}^{\lambda-1}$.

Let $\Pi_{\mathrm{hit\text{-}y}}$ project $\ket{x, d, \mathrm{anc}} \ket{y}_x \ket{D_{\neq x}}$ onto states where $y \in \mathrm{Im}(D_{\neq x})$. Using Lemma 4.2:
$$\|\Pi_{\mathrm{hit\text{-}y}} \ket{\widetilde{\Psi}_Q}\| \le \|\Pi_{\mathrm{coll}} \ket{\Psi_Q}\| + \|\Pi_{\mathrm{hit\text{-}y}} V_{\mathrm{out}} (I - \Pi_{\mathrm{coll}}) \ket{\Psi_Q}\|.$$
On any orthogonal block $(x, d, \mathrm{anc}, D_{\neq x})$ with collision-free $D_{\neq x}$ and $S := \mathrm{Im}(D_{\neq x})$ ($|S| \le Q$), coordinate $x$ of $(I - \Pi_{\mathrm{coll}})\ket{\Psi_Q}$ is $\ket{v} = \alpha_\bot \ket{\bot} + \sum_{z \notin S} \alpha_z \ket{z}$. Applying $\Pi_S V_x$ gives $\alpha_\bot \Pi_S \ket{+} - (\frac{1}{\sqrt{M}}\sum_{z \notin S} \alpha_z)\Pi_S \ket{+}$, whose norm is at most $(|\alpha_\bot| + \|\ket{v_{\neq \bot}}\|)\sqrt{|S|/M} \le \sqrt{2Q/M}\|\ket{v}\|$. Summing over all blocks gives:
$$\|\Pi_{\mathrm{hit\text{-}y}} \ket{\widetilde{\Psi}_Q}\| \le 3\frac{Q^{3/2}}{\sqrt{M}} + \sqrt{\frac{2Q}{M}} \le 5\frac{Q^{3/2}}{\sqrt{M}}.$$

Set $\ket{\widetilde{\Psi}_{\mathrm{good}}} := (I - \Pi_{\mathrm{hit\text{-}y}})\ket{\widetilde{\Psi}_Q}$. Since $\mathrm{Decomp}_{\neq x}$ is unitary and $\|M_{\mathrm{sign}}\| \le 1$, replacing $\ket{\widetilde{\Psi}_Q}$ by $\ket{\widetilde{\Psi}_{\mathrm{good}}}$ shifts $\bra{\Psi_{\mathrm{real}}} M_{\mathrm{sign}} \ket{\Psi_{\mathrm{real}}}$ by at most $2\|\Pi_{\mathrm{hit\text{-}y}}\ket{\widetilde{\Psi}_Q}\| \le 10 Q^{3/2}/\sqrt{M}$.

Expand $\ket{\widetilde{\Psi}_{\mathrm{good}}} = \sum_{x, d, \mathrm{anc}, y} \ket{x, d, \mathrm{anc}, y} \otimes \ket{\phi_{x, d, \mathrm{anc}, y}}$ with weights $w_{x, d, \mathrm{anc}, y} := \|\ket{\phi_{x, d, \mathrm{anc}, y}}\|^2$ ($\sum w \le 1$). Fix any $(x, d, \mathrm{anc}, y)$ with $d \neq 0^\lambda$ and $w > 0$, and let $\ket{\psi} := \ket{\phi_{x, d, \mathrm{anc}, y}}/\sqrt{w}$ be the normalized state on coordinates $u \neq x$. Every database $D$ in the support of $\ket{\psi}$ satisfies $|D| \le Q$ and $y \notin \mathrm{Im}(D)$.

For each $u \neq x$, define the pairwise orthogonal projectors on $\bigotimes_{v \neq x} \mathcal{H}_v$ (restricted to $\{0,1\}^{\lambda-1}$, excluding $\bot$):
$$\Pi_{=1, u} := \ket{y}\bra{y}_u \otimes \bigotimes_{v \notin \{x, u\}} \sum_{z \neq y} \ket{z}\bra{z}_v, \qquad \Pi_{\mathrm{none}} := \bigotimes_{v \neq x} \sum_{z \neq y} \ket{z}\bra{z}_v.$$
Split $\ket{\psi} = \ket{\psi^{u \in D}} + \ket{\psi^{u \notin D}}$ according to whether $D(u) \neq \bot$ or $D(u) = \bot$, and set
$$\ket{\alpha_u} := \Pi_{=1, u} \mathrm{Decomp}_{\neq x} \ket{\psi^{u \in D}}, \qquad \ket{\beta_u} := \Pi_{=1, u} \mathrm{Decomp}_{\neq x} \ket{\psi^{u \notin D}},$$
so that $\bra{\psi} \mathrm{Decomp}_{\neq x}^\dagger M_{\mathrm{sign}} \mathrm{Decomp}_{\neq x} \ket{\psi} = \sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} \|\ket{\alpha_u} + \ket{\beta_u}\|^2$.

1. **Bound on $\sum_{u \neq x} \|\ket{\alpha_u}\|^2$:**
   Because $y \notin \mathrm{Im}(D)$ in $\ket{\psi}$, coordinate $u$ of $\ket{\psi^{u \in D}}$ is supported solely on $\mathrm{span}\{\ket{z} : z \in \{0,1\}^{\lambda-1} \setminus \{y\}\}$. For any vector $\ket{\eta} = \sum_{z \neq y} c_z \ket{z}$, we have $\bra{y} V_u \ket{\eta} = -\frac{1}{M}\sum_{z \neq y} c_z$, hence $\|\ket{y}\bra{y}_u V_u \ket{\eta}\| \le \frac{\sqrt{M-1}}{M}\|\ket{\eta}\| < \frac{1}{\sqrt{M}}\|\ket{\eta}\|$. Since $\Pi_{=1, u} \le \ket{y}\bra{y}_u$ and $\mathrm{Decomp}_{\neq x, u}$ is unitary:
   $$\sum_{u \neq x} \|\ket{\alpha_u}\|^2 \le \frac{1}{M} \sum_{u \neq x} \|\ket{\psi^{u \in D}}\|^2 = \frac{1}{M} \mathbb{E}_{D \sim |\psi|^2}[|D|] \le \frac{Q}{M}.$$
   Since $\{\Pi_{=1, u}\}_{u \neq x}$ are pairwise orthogonal, $\sum_{u \neq x} \|\ket{\alpha_u} + \ket{\beta_u}\|^2 \le \|\mathrm{Decomp}_{\neq x}\ket{\psi}\|^2 = 1$, whence by the $\ell_2$ triangle inequality $(\sum_u \|\ket{\beta_u}\|^2)^{1/2} \le 1 + \sqrt{Q/M}$, and by Cauchy–Schwarz:
   $$\sum_{u \neq x} \Big| \|\ket{\alpha_u} + \ket{\beta_u}\|^2 - \|\ket{\beta_u}\|^2 \Big| \le \sum_u \|\ket{\alpha_u}\|^2 + 2 \left(\sum_u \|\ket{\alpha_u}\|^2\right)^{1/2} \left(\sum_u \|\ket{\beta_u}\|^2\right)^{1/2} \le 2\sqrt{\frac{Q}{M}} + \frac{3Q}{M}.$$

2. **Exact Evaluation and Cancellation of $\sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} \|\ket{\beta_u}\|^2$:**
   On $\ket{\psi^{u \notin D}}$, coordinate $u$ is $\ket{\bot}_u$, which $V_u$ maps to $\ket{+}_u = \frac{1}{\sqrt{M}}\ket{y}_u + \frac{1}{\sqrt{M}}\sum_{z \neq y} \ket{z}_u$ (zero $\ket{\bot}_u$ component!). Comparing the projection of coordinate $u$ onto $\ket{y}_u$ (weight $1/M$) versus $\sum_{z \neq y} \ket{z}\bra{z}_u$ (weight $(M-1)/M$) gives the **exact identity** for every $u \neq x$:
   $$\|\ket{\beta_u}\|^2 = \frac{1}{M - 1} \left\| \Pi_{\mathrm{none}} \mathrm{Decomp}_{\neq x} \ket{\psi^{u \notin D}} \right\|^2.$$
   Writing $\ket{\psi^{u \notin D}} = \ket{\psi} - \ket{\psi^{u \in D}}$, define $\ket{\Gamma} := \Pi_{\mathrm{none}} \mathrm{Decomp}_{\neq x} \ket{\psi}$ (independent of $u$, with $\|\ket{\Gamma}\| \le 1$) and $\ket{\gamma_u} := \Pi_{\mathrm{none}} \mathrm{Decomp}_{\neq x} \ket{\psi^{u \in D}}$. Expanding $\|\ket{\Gamma} - \ket{\gamma_u}\|^2$ and summing with $(-1)^{d \cdot (x \oplus u)}$ over all $u \neq x$:
   - First term: $\frac{\|\ket{\Gamma}\|^2}{M-1} \sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} = -\frac{\|\ket{\Gamma}\|^2}{M-1}$ (since $d \neq 0^\lambda \implies \sum_{u \in \{0,1\}^\lambda} (-1)^{d \cdot (x \oplus u)} = 0$), magnitude $\le \frac{1}{M-1}$.
   - Third term: $\frac{1}{M-1}\sum_{u \neq x} \|\ket{\gamma_u}\|^2 \le \frac{1}{M-1}\sum_{u \neq x} \|\ket{\psi^{u \in D}}\|^2 \le \frac{Q}{M-1}$.
   - Cross term: define $\ket{\Xi} := \sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} \ket{\psi^{u \in D}}$. In the database basis $\ket{D}$, each basis state $\ket{D}$ has coefficient $c_D \sum_{u \in \mathrm{Dom}(D)} (-1)^{d \cdot (x \oplus u)}$, whose magnitude is at most $|D| \cdot |c_D| \le Q |c_D|$; hence $\|\ket{\Xi}\| \le Q \|\ket{\psi}\| = Q$. By Cauchy–Schwarz:
     $$\frac{2}{M-1}\left|\sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} \langle \Gamma | \gamma_u \rangle\right| = \frac{2}{M-1}\left|\bra{\Gamma}\Pi_{\mathrm{none}}\mathrm{Decomp}_{\neq x}\ket{\Xi}\right| \le \frac{2Q}{M-1}.$$
   Combining all three terms gives $\left|\sum_{u \neq x} (-1)^{d \cdot (x \oplus u)} \|\ket{\beta_u}\|^2\right| \le \frac{3Q + 1}{M - 1}$.

Summing over $(x, d, \mathrm{anc}, y)$ weighted by $w_{x, d, \mathrm{anc}, y}$ ($\sum w \le 1$) and using $1 \le Q < M$ and $M \ge 4$ (so $3Q/M \le 1.5 Q^{3/2}/\sqrt{M}$ and $(3Q+1)/(M-1) \le 4Q / (\frac{3}{4}M) \le \frac{8}{3} Q^{3/2}/\sqrt{M} < 3 Q^{3/2}/\sqrt{M}$) yields:
$$\Delta(\mathcal{B}) \le 10\frac{Q^{3/2}}{\sqrt{M}} + 2\sqrt{\frac{Q}{M}} + \frac{3Q}{M} + \frac{3Q+1}{M-1} \le 18 \frac{Q^{3/2}}{\sqrt{M}}. \quad \square$$

**Lemma 4.4 (Post-Quantum AHCB with Trapdoor Oracle $\mathcal{F}$ via BBBV).**
For any $Q$-query quantum algorithm $\mathcal{B}^{\mathcal{F}}(k^*)$ ($Q \ge 1$, $\lambda \ge 3$) given a random challenge key $k^* = \mathsf{PK}_\lambda(t^*)$ ($t^* \gets \{0,1\}^{2\lambda}$), its signed AHCB bias on $H_{\lambda, k^*}$ satisfies:
$$\Delta(\mathcal{B}^{\mathcal{F}}) \le 30 \frac{Q^{3/2}}{2^{\lambda/2}}.$$

*Proof.*
Couple $(\mathcal{F}, t^*, k^*)$ with a hybrid oracle $\mathcal{F}'$ as follows: sample a uniformly random injection $\mathsf{PK}'_\lambda : \{0,1\}^{2\lambda} \to \{0,1\}^{4\lambda}$, independently sample $k^* \gets \{0,1\}^{4\lambda} \setminus \mathrm{Im}(\mathsf{PK}'_\lambda)$ and $t^* \gets \{0,1\}^{2\lambda}$, and independently sample all random functions $H_{\lambda', k}$ (defining $\mathsf{Inv}'_\lambda$ from $\mathsf{PK}'_\lambda$ and $H$). Obtain $\mathcal{F}$ from $\mathcal{F}'$ by reprogramming only $\mathsf{PK}_\lambda(t^*) := k^*$ and $\mathsf{Inv}_\lambda(t^*, \cdot)$ accordingly. Then $(\mathcal{F}, t^*, k^*)$ has the exact target distribution, while in $\mathcal{F}'$:
1. $t^* \in \{0,1\}^{2\lambda}$ is uniformly random and completely independent of $(\mathcal{F}', k^*)$;
2. $\mathcal{F}$ and $\mathcal{F}'$ differ only on queries to $\mathsf{PK}_\lambda(t^*)$ and $\mathsf{Inv}_\lambda(t^*, \cdot)$;
3. $H_{\lambda, k^*}$ is completely independent of $(k^*, \mathsf{PK}', \mathsf{Inv}', \{H_{\lambda', k'}\}_{(\lambda', k') \neq (\lambda, k^*)})$.

By the BBBV hybrid bound (`quant-ph/9701001`, Theorem 3.3), letting $\ket{\psi_j}$ be the state of $\mathcal{B}^{\mathcal{F}'}(k^*)$ before its $j$-th query and $\Pi_t$ the projector onto queries to $\mathsf{PK}_\lambda(t)$ or $\mathsf{Inv}_\lambda(t, \cdot)$, we have $\sum_{t \in \{0,1\}^{2\lambda}} \|\Pi_t \ket{\psi_j}\|^2 \le 1$, so by Jensen's inequality over independent $t^* \gets \{0,1\}^{2\lambda}$:
$$\mathbb{E}\!\left[\|\ket{\psi_{\mathrm{final}}^{\mathcal{F}}} - \ket{\psi_{\mathrm{final}}^{\mathcal{F}'}}\|\right] \le 2 \mathbb{E}\!\left[\sqrt{Q \sum_{j=1}^Q \|\Pi_{t^*} \ket{\psi_j}\|^2}\right] \le 2 \sqrt{Q \cdot \frac{Q}{2^{2\lambda}}} = \frac{2Q}{2^\lambda}.$$
Since $|\Delta(\mathcal{B}^{\mathcal{F}}) - \Delta(\mathcal{B}^{\mathcal{F}'})| \le 2 \cdot \mathbb{E}[\|\ket{\psi_{\mathrm{final}}^{\mathcal{F}}} - \ket{\psi_{\mathrm{final}}^{\mathcal{F}'}}\|] \le 4Q / 2^\lambda$, fixing all of $\mathcal{F}'$ except $H_{\lambda, k^*}$ and applying Lemma 4.3 ($M = 2^{\lambda-1}$) gives:
$$\Delta(\mathcal{B}^{\mathcal{F}}) \le 18 \sqrt{2} \frac{Q^{3/2}}{2^{\lambda/2}} + \frac{4Q}{2^\lambda} \le 30 \frac{Q^{3/2}}{2^{\lambda/2}}. \quad \square$$

### 4.4 Soundness Against Classical PPT Provers Querying $\mathcal{O} = (\mathcal{F}, \mathcal{S})$ and Proof of Theorem 3

**Theorem 3 (Unconditional Classical Oracle Separation: 4-Message IPoQ $\not\to$ DVQA).**
Let $\mathcal{O} = (\mathcal{F}, \mathcal{S})$ be sampled by first sampling $\mathcal{F}$ as in Section 4.1 and then sampling $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$ as in Section 2.1. With probability $1$ over $\mathcal{O}$:
1. The 4-message (2-round) protocol $\Pi_{\mathrm{4msg}}^{\mathcal{F}} = (P_Q^{\mathcal{F}}, V^{\mathcal{F}})$ is an IPoQ relative to $\mathcal{O}$: for every uniform classical prover $P_C^{\mathcal{O}} \in \mathsf{PPT}^{\mathcal{O}}$ and all sufficiently large $\lambda$,
   $$\Pr\!\left[\langle V^{\mathcal{F}}(1^\lambda), P_Q^{\mathcal{F}}(1^\lambda) \rangle = 1\right] \ge \frac{3}{4} + \frac{1}{2 e^2} - 2^{-\lambda/3}, \qquad \Pr\!\left[\langle V^{\mathcal{F}}(1^\lambda), P_C^{\mathcal{O}}(1^\lambda) \rangle = 1\right] \le \frac{3}{4} + \frac{1}{4 e^2},$$
   yielding a constant completeness–soundness gap $\ge \frac{1}{4 e^2} - 2^{-\lambda/3} > 0.033$. (Moreover, $m(\lambda) = \Theta(\lambda)$ sequential repetitions with acceptance threshold $\tau = \frac{3}{4} + \frac{1}{4 e^2}$ amplify this to completeness $1 - 2^{-\Omega(\lambda)}$ and soundness $2^{-\Omega(\lambda)}$.)
2. $\mathsf{BQP}^{\mathcal{O}} = \mathsf{BPP}^{\mathcal{O}}$, $\mathsf{SampBQP}^{\mathcal{O}} = \mathsf{SampBPP}^{\mathcal{O}}$, and **no DVQA experiment of any kind** (Uniform, Signed, or Literal, even with non-uniform $(\mathsf{Setup}, P_{\mathrm{off}})$ and unbounded $\mathcal{A}$) exists relative to $\mathcal{O}$.

**Corollary 3.1 (Impossibility of Relativizing / Black-Box Compilers).**
*There is no relativizing (and in particular no black-box) compiler that transforms an arbitrary interactive proof of quantumness — even a 4-message (2-round) IPoQ — into a designated-verifiable quantum advantage (DVQA) experiment.*

#### Proof of Theorem 3

Part (2) holds with probability $1$ by Theorem 2 (conditioning on $\mathcal{F}$ and integrating over $\mathcal{F}$), and the completeness bound in Part (1) holds with probability $1$ by Lemma 4.1. It remains to prove soundness in Part (1).

Fix any uniform classical PPT oracle Turing machine $P_C$, running in time $T(\lambda) = \mathrm{poly}(\lambda)$, and set $\delta := \frac{1}{4 e^2} \approx 0.03383$. For any fixed oracle $\mathcal{O} = (\mathcal{F}, \mathcal{S})$, let
$$p(\mathcal{O}) := \Pr_{t, c, \omega}\!\left[\langle V^{\mathcal{F}}(1^\lambda; t, c), P_C^{\mathcal{O}}(1^\lambda; \omega) \rangle = 1\right],$$
and define the bad oracle event $B_{P_C, \lambda} := \{\mathcal{O} : p(\mathcal{O}) > \frac{3}{4} + \delta\}$.

For any fixed $\mathcal{O}$, consider rewinding $P_C^{\mathcal{O}}(k; \omega)$ on a random key $k = \mathsf{PK}_\lambda(t)$ ($t \gets \{0,1\}^{2\lambda}$): run Round 1 to obtain $(y, \mathsf{st})$, then run Round 2 on $c = 0$ to obtain $a_0$ and on $c = 1$ to obtain $d$. Define the events:
- $E_{\mathrm{two}} := \{|H_{\lambda, k}^{-1}(y)| = 2\}$ (write $H_{\lambda, k}^{-1}(y) = \{x_0, x_1\}$ and $p_{\mathrm{two}} := \Pr[E_{\mathrm{two}} \mid \mathcal{O}]$);
- $E_0 := E_{\mathrm{two}} \land \{H_{\lambda, k}(a_0) = y\}$;
- $E_1 := E_{\mathrm{two}} \land \{d \neq 0^\lambda \land d \cdot (x_0 \oplus x_1) = 0\}$;
- $E_1' := E_{\mathrm{two}} \land \{d \neq 0^\lambda \land d \cdot (x_0 \oplus x_1) = 1\}$.

Notice that $E_0, E_1, E_1' \subseteq E_{\mathrm{two}}$ and $E_1 \cap E_1' = \varnothing$. Therefore, conditioned on $\mathcal{O}$:
$$\Pr[E_0 \cap E_1 \mid \mathcal{O}] \ge \Pr[E_0 \mid \mathcal{O}] + \Pr[E_1 \mid \mathcal{O}] - p_{\mathrm{two}}, \qquad \Pr[E_0 \cap E_1' \mid \mathcal{O}] \le \Pr[E_{\mathrm{two}} \setminus E_1 \mid \mathcal{O}] = p_{\mathrm{two}} - \Pr[E_1 \mid \mathcal{O}].$$
Subtracting and using $\Pr[E_0 \mid \mathcal{O}] \le p_{\mathrm{two}}$, the signed AHCB bias $\Delta(\mathcal{O}) := \Pr[E_0 \cap E_1 \mid \mathcal{O}] - \Pr[E_0 \cap E_1' \mid \mathcal{O}]$ satisfies:
$$\Delta(\mathcal{O}) \ge \Pr[E_0 \mid \mathcal{O}] + 2\Pr[E_1 \mid \mathcal{O}] - 2 p_{\mathrm{two}} \ge 2\Pr[E_0 \mid \mathcal{O}] + 2\Pr[E_1 \mid \mathcal{O}] - 3 p_{\mathrm{two}} = 4\!\left(p(\mathcal{O}) - \frac{3}{4}\right),$$
because $p(\mathcal{O}) = \frac{3}{4}(1 - p_{\mathrm{two}}) + \frac{1}{2}(\Pr[E_0 \mid \mathcal{O}] + \Pr[E_1 \mid \mathcal{O}])$. Notice that $p_{\mathrm{two}}$ has **canceled identically**!

Now construct the quantum AHCB adversary $\mathcal{B}^{\mathcal{F}}(k^*)$ (making **zero** queries to $\mathcal{S}$!):
1. Set $s := \lceil 8 \lambda / \delta^2 \rceil = \Theta(\lambda)$. Initialize the exact compressed oracle database $\mathsf{DB} = \ket{\varnothing}$ from Theorem 1 (Part 3) with capacity $M_{\mathrm{cap}} := (s + 2) T(\lambda) \cdot T(\lambda)^2$.
2. For $j = 1, \dots, s$: sample independent $t^{(j)} \gets \{0,1\}^{2\lambda}$, $c^{(j)} \gets \{0,1\}$, and coins $\omega^{(j)}$; compute $k^{(j)} = \mathsf{PK}_\lambda(t^{(j)})$; simulate $\langle V^{\mathcal{F}}(t^{(j)}, c^{(j)}), P_C^{\mathcal{F}, \mathcal{S}}(k^{(j)}; \omega^{(j)}) \rangle$ using $\mathsf{DB}$ (measuring register $B$ after each classical query of $P_C$ to $\mathcal{S}$), obtaining indicator $X^{(j)} \in \{0,1\}$.
3. Compute $\widehat{p} := \frac{1}{s}\sum_{j=1}^s X^{(j)}$. If $\widehat{p} < \frac{3}{4} + \frac{3\delta}{4}$, output $\bot$ (contributing $0$ to $\Delta(\mathcal{B})$) and halt.
4. Otherwise, sample fresh coins $\omega^*$, simulate Round 1 of $P_C^{\mathcal{F}, \mathcal{S}}(k^*; \omega^*)$ against the **current** $\mathsf{DB}$ to obtain $(y^*, \mathsf{st}^*)$, rewind $P_C$ on $c = 0$ and $c = 1$ against the **current** $\mathsf{DB}$ to obtain $a_0^*$ and $d^*$, and output $(a_0^*, d^*)$!

By Theorem 1 (Part 3), for every fixed $\mathcal{F}$, the joint distribution of all $s$ test outcomes and the rewound challenge output $(a_0^*, d^*)$ produced by $\mathcal{B}^{\mathcal{F}}(k^*)$ is **identically equal** to sampling $\mathcal{S} \gets \mathcal{D}_{\mathcal{F}}$ once and executing Steps 2–4 classically against $\mathcal{O} = (\mathcal{F}, \mathcal{S})$. Conditioned on any fixed $\mathcal{O}$, the test indicators $X^{(1)}, \dots, X^{(s)}$ are i.i.d. $\mathrm{Bernoulli}(p(\mathcal{O}))$ variables independent of $(t^*, \omega^*, a_0^*, d^*)$. Let $q(\mathcal{O}) := \Pr[\widehat{p} \ge \frac{3}{4} + \frac{3\delta}{4} \mid \mathcal{O}]$. By Hoeffding's inequality ($2 s (\delta/4)^2 \ge \lambda$):
- If $p(\mathcal{O}) > \frac{3}{4} + \delta$ (event $B_{P_C, \lambda}$): $q(\mathcal{O}) \ge 1 - 2 e^{-\lambda}$ and $\Delta(\mathcal{O}) \ge 4\delta$;
- If $\frac{3}{4} + \frac{\delta}{2} \le p(\mathcal{O}) \le \frac{3}{4} + \delta$: $q(\mathcal{O}) \ge 0$ and $\Delta(\mathcal{O}) \ge 2\delta > 0$;
- If $p(\mathcal{O}) < \frac{3}{4} + \frac{\delta}{2}$: $q(\mathcal{O}) \le 2 e^{-\lambda}$ and $|\Delta(\mathcal{O})| \le 1$.

Therefore:
$$\Delta(\mathcal{B}^{\mathcal{F}}) = \mathbb{E}_{\mathcal{O}}\!\left[q(\mathcal{O}) \Delta(\mathcal{O})\right] \ge 4\delta (1 - 2 e^{-\lambda}) \Pr_{\mathcal{O}}[B_{P_C, \lambda}] - 2 e^{-\lambda}.$$
On the other hand, by Theorem 1 (Part 3), $\mathcal{B}^{\mathcal{F}}$ makes at most $Q_{\mathrm{tot}} \le (s + 2) T(\lambda) (1 + T(\lambda)^2) + 2s = \mathrm{poly}(\lambda)$ quantum queries to $\mathcal{F}$, so Lemma 4.4 gives $\Delta(\mathcal{B}^{\mathcal{F}}) \le 30 Q_{\mathrm{tot}}^{3/2} / 2^{\lambda/2}$. Rearranging:
$$\Pr_{\mathcal{O}}[B_{P_C, \lambda}] \le \frac{2 e^{-\lambda} + 30 Q_{\mathrm{tot}}^{3/2} / 2^{\lambda/2}}{4\delta (1 - 2 e^{-\lambda})} = O\!\left(\frac{\mathrm{poly}(\lambda)}{2^{\lambda/2}}\right).$$
This bound is summable over $\lambda \ge 3$. By the Borel–Cantelli lemma and a union bound over the countable set of all uniform classical PPT oracle Turing machines $P_C$, with probability $1$ over $\mathcal{O}$, every uniform PPT prover satisfies $p(\mathcal{O}) \le \frac{3}{4} + \frac{1}{4e^2}$ for all sufficiently large $\lambda$.

*(Sequential amplification remark.)* Repeating $\Pi_{\mathrm{4msg}}^{\mathcal{F}}$ sequentially $m(\lambda) = \lceil 8 \lambda / \delta^2 \rceil$ times with fresh keys and accepting iff at least $(\frac{3}{4} + \delta) m$ trials pass gives completeness $1 - e^{-\Omega(\lambda)}$ by Hoeffding's inequality; for soundness, applying the exact same estimator-rewinding reduction at each trial $i \in [m]$ (conditioning on the classical history $\mathcal{H}_{i-1}$ of trials $1, \dots, i-1$ and bounding $\Pr[\mathbb{E}[X_i \mid \mathcal{H}_{i-1}] > \frac{3}{4} + \frac{\delta}{2}] \le O(\mathrm{poly}(\lambda)/2^{\lambda/2})$) together with the Azuma–Hoeffding martingale inequality yields overall soundness $2^{-\Omega(\lambda)}$. $\square$

---

## 5. Barrier Against White-Box Compilers for Plain-Model TCF-Based IPoQs (Theorem 4)

We now directly address the `entry_point` of PC-12695 (*protocols based on trapdoor claw-free functions*) by setting the base oracle $\mathcal{F} = \varnothing$ and using the pure hierarchical quantum-sampling oracle $\mathcal{S} \gets \mathcal{D}_{\varnothing}$ alone.

Recall that a plain-model *post-quantum Noisy Trapdoor Claw-Free Function (NTCF) family with Adaptive Hardcore Bit* (Brakerski–Christiano–Mahadev–Vazirani–Vidick, `arXiv:1804.00640`; cf. Definition C.1 of `arXiv:2405.15736`) consists of $(\mathsf{Gen}_{\mathrm{TCF}}, \mathsf{Inv}_{\mathrm{TCF}}, \mathsf{Chk}_{\mathrm{TCF}}, \mathsf{Samp}_{\mathrm{TCF}})$ (with $c_{\mathrm{TCF}} = 1$ for the LWE construction of `arXiv:1804.00640`) such that for every plain-model uniform QPT algorithm $\mathcal{B}$,
$$\left|\Pr_{(k, t_k) \gets \mathsf{Gen}_{\mathrm{TCF}}(1^\lambda)}[\mathcal{B}(k) \in H_k] - \Pr_{(k, t_k) \gets \mathsf{Gen}_{\mathrm{TCF}}(1^\lambda)}[\mathcal{B}(k) \in \overline{H}_k]\right| = \mathrm{negl}(\lambda),$$
where $H_k, \overline{H}_k$ are the valid and negated hardcore-bit tuple sets. In Brakerski et al.'s 4-message TCF-PoQ $\Pi_{\mathrm{TCF}} = (P_Q, V)$:
- $V$ samples $(k, t_k) \gets \mathsf{Gen}_{\mathrm{TCF}}(1^\lambda)$ and sends $k$;
- $P_Q$ prepares the range superposition via $\mathsf{Samp}_{\mathrm{TCF}}$, measures $y$, and sends $y$;
- $V$ sends $c \gets \{0,1\}$;
- $P_Q$ answers $a_0 = (b, x)$ (preimage test, $c=0$) or $a_1 = (d, e)$ (equation test, $c=1$);
- Completeness is $1 - \mathrm{negl}(\lambda)$, and neither $P_Q$ nor $V$ queries $\mathcal{S}$.

**Theorem 4 (Preservation of Plain-Model Post-Quantum Cryptography and TCF-PoQ Alongside Elimination of All Plain-Model DVQA).**
Let $\mathcal{S} \gets \mathcal{D}_{\varnothing}$ be the pure hierarchical quantum-sampling oracle (with $\mathcal{F} = \varnothing$). Then:
1. *(Preservation of All Post-Quantum Falsifiable Assumptions)* Every plain-model cryptographic game that is hard against uniform plain-model QPT adversaries (including post-quantum LWE, post-quantum NTCFs with AHCB, post-quantum FHE, post-quantum iO, and post-quantum OWFs) remains unbroken on average over $\mathcal{S} \gets \mathcal{D}_{\varnothing}$ against all uniform QPT adversaries $M^{\mathcal{S}}$ querying $\mathcal{S}$.
2. *(Preservation of Plain-Model TCF-PoQ)* Assuming the plain-model LWE-based post-quantum NTCF with AHCB of `arXiv:1804.00640`, with probability $1$ over $\mathcal{S} \gets \mathcal{D}_{\varnothing}$, Brakerski et al.'s **plain-model** 4-message TCF-PoQ $(P_Q, V)$ remains a valid IPoQ relative to $\mathcal{S}$: for every uniform classical prover $P_C^{\mathcal{S}} \in \mathsf{PPT}^{\mathcal{S}}$,
   $$\Pr\!\left[\langle V(1^\lambda), P_C^{\mathcal{S}}(1^\lambda) \rangle = 1\right] \le \frac{3}{4} + \mathrm{negl}(\lambda),$$
   while completeness remains $1 - \mathrm{negl}(\lambda)$.
3. *(Elimination of All Plain-Model DVQA)* Simultaneously, with probability $1$ over $\mathcal{S} \gets \mathcal{D}_{\varnothing}$, **every** plain-model (or $\mathcal{S}$-relativized) candidate DVQA experiment $(\mathsf{Setup}, P_{\mathrm{off}})$ — regardless of how it was constructed from the white-box code of $(P_Q, V)$ — is broken in total variation distance $\mathrm{negl}(\lambda)$ by a classical PPT simulator $\mathsf{Sim}^{\mathcal{S}}$, even in the Literal DVQA sense and against computationally unbounded distinguishers $\mathcal{A}$.

**Corollary 4.1 (Barrier Against White-Box TCF-to-DVQA Compilers and Necessity of Non-Relativizing Mechanisms).**
*Assuming post-quantum LWE, no compiler — not even a fully non-black-box (white-box) compiler with arbitrary access to the circuits of Brakerski et al.'s TCF-based IPoQ — can output a plain-model DVQA experiment whose soundness against classical PPT simulators is proved by a reduction to any post-quantum falsifiable assumption (such as LWE, FHE, iO, or OWF) that relativizes to $\mathcal{S}$ (in particular, any black-box-in-$\mathsf{Sim}$ reduction). Equivalently, any valid compiler from TCF-based IPoQs to DVQA must necessarily rely on a mechanism falsified by $\mathcal{S}$:*
- *(i) non-relativizing white-box classical knowledge assumptions (such as $t$-KEA or LK-$\varepsilon$ in `arXiv:2405.15736`, which fail relative to $\mathcal{S}$ because $\mathsf{Sim}^{\mathcal{S}}$ delegates range-superposition sampling to $\mathcal{S}$ without classically knowing a preimage);*
- *(ii) classical-vs-quantum oracle-access asymmetry (such as Fiat–Shamir in the ROM in `arXiv:2310.14464` / `arXiv:1911.08101`, which fails when classical simulators can query $\mathcal{S}$ built on top of the random oracle); or*
- *(iii) a quantumly-broken classical hardness assumption (such as Factoring or DDH, which $\mathcal{S}$ solves classically by simulating Shor's algorithm).*

#### Proof of Theorem 4

Part (1) follows immediately from Theorem 1 (Part 1 with $\mathcal{F} = \varnothing$): for any QPT game adversary $M^{\mathcal{S}}$, the oracle-free QPT simulator $\widetilde{M}$ achieves the identical winning probability as $M^{\mathcal{S}}$ averaged over $\mathcal{S} \gets \mathcal{D}_{\varnothing}$. Part (3) is the special case $\mathcal{F} = \varnothing$ of Theorem 2.

For Part (2), fix any uniform classical PPT oracle machine $P_C$ and any integer $c \in \mathbb{N}$, and define the bad event
$$B_{P_C, c, \lambda} := \left\{\mathcal{S} : p(\mathcal{S}) > \frac{3}{4} + \lambda^{-c}\right\}, \qquad p(\mathcal{S}) := \Pr[\langle V(1^\lambda), P_C^{\mathcal{S}}(1^\lambda) \rangle = 1].$$
For any fixed $\mathcal{S}$, rewinding $P_C^{\mathcal{S}}$ on $(k, t_k) \gets \mathsf{Gen}_{\mathrm{TCF}}(1^\lambda)$ gives events $E_0$ (passes $c=0$), $E_1$ (passes $c=1$), and $E_1'$ (passes $c=0$'s domain conditions with valid $d$ and negated hardcore bit). On the good key set $\mathcal{I}_{\mathrm{TCF}}$ ($\Pr[\neg\mathcal{I}_{\mathrm{TCF}}] = \mathrm{negl}(\lambda)$), $(b, x, d, e) \in H_k$ whenever $E_0 \cap E_1$ holds and $(b, x, d, e) \in \overline{H}_k$ whenever $E_0 \cap E_1'$ holds, with $E_1 \cap E_1' = \varnothing$. Therefore,
$$\Delta_{\mathrm{TCF}}(\mathcal{S}) := \Pr[(b, x, d, e) \in H_k \mid \mathcal{S}] - \Pr[(b, x, d, e) \in \overline{H}_k \mid \mathcal{S}] \ge \Pr[E_0 \cap E_1 \mid \mathcal{S}] - \Pr[E_0 \cap E_1' \mid \mathcal{S}] - \mathrm{negl}(\lambda)$$
$$\ge \Pr[E_0 \mid \mathcal{S}] + 2\Pr[E_1 \mid \mathcal{S}] - 2 - \mathrm{negl}(\lambda) \ge 4\!\left(p(\mathcal{S}) - \frac{3}{4}\right) - \mathrm{negl}(\lambda).$$
Run the exact same estimator-and-rewinding adversary $\mathcal{B}(k^*)$ as in the proof of Theorem 3, with $\delta(\lambda) := \lambda^{-c}$, $s(\lambda) := \lceil 8 \lambda^{2c + 1} \rceil = \mathrm{poly}(\lambda)$ independent test keys $(k^{(j)}, t^{(j)}) \gets \mathsf{Gen}_{\mathrm{TCF}}(1^\lambda)$, and Theorem 1 (Part 3 with $\mathcal{F} = \varnothing$) to simulate $\mathcal{S}$ with zero error! Since $\mathcal{B}$ is a **plain-model** uniform QPT algorithm (zero oracle queries!), post-quantum AHCB implies $\Delta_{\mathrm{TCF}}(\mathcal{B}) = \mu(\lambda) = \mathrm{negl}(\lambda)$. By the identical three-region Hoeffding split ($2 s (\delta/4)^2 \ge \lambda$),
$$4 \lambda^{-c} (1 - 2 e^{-\lambda}) \Pr_{\mathcal{S}}[B_{P_C, c, \lambda}] - 2 e^{-\lambda} - \mathrm{negl}(\lambda) \le \mu(\lambda),$$
whence $\Pr_{\mathcal{S}}[B_{P_C, c, \lambda}] \le \lambda^c \cdot \mathrm{negl}(\lambda) = \mathrm{negl}(\lambda) = O(\lambda^{-2})$. Thus $\sum_{\lambda=1}^{\infty} \Pr_{\mathcal{S}}[B_{P_C, c, \lambda}] < \infty$. By the Borel–Cantelli lemma and a union bound over all countably many pairs $(P_C, c) \in \mathsf{PPT} \times \mathbb{N}$, with probability $1$ over $\mathcal{S}$, every uniform classical PPT prover $P_C^{\mathcal{S}}$ satisfies $p(\mathcal{S}) \le \frac{3}{4} + \mathrm{negl}(\lambda)$. $\square$

---

## 6. Verified Sources

1. N.-h. Chia, H. Fu, F. Song, and P. Yao, *A Cryptographic Perspective on the Verifiability of Quantum Advantage*, https://arxiv.org/abs/2310.14464 (Definitions 6.1–6.2 and Section 1.1 open problem).
2. P. Arabadjieva, A. Gheorghiu, V. Gitton, and T. Metger, *Single-Round Proofs of Quantumness from Knowledge Assumptions*, https://arxiv.org/abs/2405.15736 (Appendix NTCF/AHCB formalism and knowledge-assumption compilation of TCF-PoQs).
3. E. Goldin, A. Lombardi, and T. Morimae, *Quantum Advantage has Few Complexity Implications*, https://arxiv.org/abs/2611.05303 (Oracle separation with $\mathsf{P}=\mathsf{NP}$ and polynomial-round PoQ vs constant-round PoQ).
4. Z. Brakerski, P. Christiano, U. Mahadev, U. Vazirani, and T. Vidick, *A Cryptographic Test of Quantumness and Certifiable Randomness from a Single Quantum Device*, https://arxiv.org/abs/1804.00640 (LWE-based post-quantum NTCF with AHCB and 4-message TCF-PoQ).
5. M. Zhandry, *How to Record Quantum Queries, and Applications to Quantum Indifferentiability*, CRYPTO 2019, https://eprint.iacr.org/2018/276 (Compressed Standard Oracle framework).
6. C. H. Bennett, E. Bernstein, G. Brassard, and U. Vazirani, *Strengths and Weaknesses of Quantum Computing*, SIAM J. Comput. 26(5):1510–1523 (1997), https://arxiv.org/abs/quant-ph/9701001 (BBBV hybrid argument).
7. G. Alagic, A. M. Childs, A. B. Grilo, and S.-H. Hung, *Non-interactive classical verification of quantum computation*, TCC 2020, https://arxiv.org/abs/1911.08101 (ROM Fiat–Shamir compilation of Brakerski et al.'s protocol).
8. T. Morimae, Y. Shirakawa, and T. Yamakawa, *Cryptographic Characterization of Quantum Advantage*, STOC 2025, https://arxiv.org/abs/2410.00499 (Relationship between IV-PoQ, OWPuzzs, quantumly-secure OWFs, and $\mathsf{SampBQP} \neq \mathsf{SampBPP}$).
9. M. Barhoush and T. Morimae, *Separating Non-Interactive Classical Verification of Quantum Computation from Falsifiable Assumptions*, https://arxiv.org/abs/2602.18034 (Black-box separation for non-interactive CVQC of $\mathsf{QMA}$).
10. K. Tomer and M. Zhandry, *On the Cryptographic Foundations of Interactive Quantum Advantage*, https://arxiv.org/abs/2510.05082 (Cryptographic lower bounds for non-trivial PoQ).
