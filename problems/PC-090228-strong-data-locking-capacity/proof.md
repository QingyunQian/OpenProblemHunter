# Structural Resolutions, Converses, and Obstructions for Strong Data-Locking Capacity (PC-90228)

## Status Summary and Scope

This document establishes **four self-contained, rigorous theorems** advancing Physics Commons **PC-90228** (*Can strong data-locking capacity strictly exceed unassisted quantum capacity?*, OpenRSI-Foundation/physics-commons `#2373`).

> **Scope and honesty note:** The full universal question of PC-90228 — whether $L_S(\mathcal{N}) = Q(\mathcal{N})$ holds for *every* finite-dimensional memoryless quantum channel $\mathcal{N}$ under *arbitrary globally entangled* encodings with sublinear Holevo loss (in particular on non-block-dephasing anti-degradable channels such as the $50\%$ erasure channel $\mathcal{E}_{1/2}$, the depolarizing channel $\mathcal{D}_p$, or the symmetric subspace channel $\mathcal{S}_2$) — remains **open**. The theorems below completely resolve PC-90228 for large structured channel and encoding classes, establish an unbounded separation $L_S \ll L_W$, resolve the Lupo–Lloyd (2015) open question on product-state strong-locking key consumption, prove that the Guha et al. (2014) regularized upper bound $L_S^{(u)\infty}$ strictly fails to recover $Q$ on anti-degradable channels, and isolate the exact zero-loss vs. sublinear-loss recovery frontier.

### Summary of Main Results

1. **Theorem 1 (Exact Strong Locking Capacity for All Block-PVM-Complement Channels & Unbounded $L_S \ll L_W$ Separation):**
   For every finite-dimensional channel $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ whose complementary channel is a block-projective classical-quantum map $\mathcal{N}^c(\rho) = \sum_{x=1}^k \mathrm{Tr}(\Pi_x \rho)\,\rho_x^E$ (with orthogonal PVM $\{\Pi_x\}$ and arbitrary mixed states $\rho_x^E$ — encompassing all dephasing channels $\Delta_p$, all generalized Schur multipliers / complements of cq-channels, all coherent block-dephasing channels, and Winter's entire family of MUB Hadamard channels $\mathcal{N}_{\mathrm{MUB},d}$),
   $$L_S(\mathcal{N}) = L_S^{(u)\infty}(\mathcal{N}) = L_S^{(u)}(\mathcal{N}) = Q(\mathcal{N}) = P(\mathcal{N}).$$
   As an immediate corollary on Winter's MUB Hadamard channels $\mathcal{N}_{\mathrm{MUB},d}$ (`arXiv:1403.6361`, Example 9), we obtain an unbounded gap between strong and weak locking capacities:
   $$L_S(\mathcal{N}_{\mathrm{MUB},d}) = Q(\mathcal{N}_{\mathrm{MUB},d}) = 1 \;\ll\; 1 + \tfrac{1}{2}\log_2 d = L_W(\mathcal{N}_{\mathrm{MUB},d}).$$

2. **Theorem 2 (No-Go for Pure Product-State & Bounded-Block-Entanglement Strong Locking; Quantitative Resolution of Lupo–Lloyd's Key-Rate Open Question):**
   For *every* finite-dimensional memoryless channel $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ ($\dim A = d \ge 2$, including the noiseless channel $\mathrm{id}_d$), any strong locking protocol using pure product codewords $|\psi_{m,k}\rangle = \bigotimes_{j=1}^n |v_{m,k,j}\rangle$ (or mixtures of at most $2^{o(n)}$ pure product codewords, or bounded-block-length entangled codewords on $(A^{\otimes b})^{\otimes \lfloor n/b \rfloor}$ for any fixed $b \ge 1$) with rate $R > 0$ and key rate $r_K = \liminf_{n\to\infty} n^{-1}\log_2 K_n$ must satisfy the explicit trade-off
   $$R \;\le\; r_K + \phi_d\!\left(\min\!\left\{1 - \frac{1}{d},\; 2\ln 2 \cdot (2d - 1)^2\, r_K\right\}\right), \qquad \phi_d(\delta) := h_2(\delta) + \delta \log_2(d-1).$$
   In particular, sublinear key ($r_K = 0$) forces $R = 0$: **no pure product-state or constant-range-entangled encoding can achieve any positive strong locking rate on any quantum channel**, and achieving any $R > 0$ with pure product states strictly requires a linear key rate $r_K > 0$, answering the open question of Lupo and Lloyd (2015, Section 7).

3. **Theorem 3 (Superadditivity, EB-Invariance, and Strict Failure of Guha et al.'s Upper Bound $L_S^{(u)\infty}$ on Anti-Degradable Channels):**
   For Guha et al.'s upper-bound functional $L_S^{(u)}(\mathcal{N}) = \max_{\{p_x,\rho_x\}}[I(X;B) - I_{\mathrm{acc}}(X;A)]$:
   - **(a) Superadditivity and existence of regularization:** $L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_2) \ge L_S^{(u)}(\mathcal{N}_1) + L_S^{(u)}(\mathcal{N}_2)$, so $L_S^{(u)\infty}(\mathcal{N}) := \lim_{n\to\infty}\frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n}) = \sup_{n \ge 1} \frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n})$ exists for every channel.
   - **(b) Data-processing monotonicity and EB invariance:** $L_S^{(u)}(\mathcal{M}\circ\mathcal{N}\circ\mathcal{P}) \le L_S^{(u)}(\mathcal{N})$ and $L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = L_S^{(u)}(\mathcal{N}_1)$ for any entanglement-breaking channel $\mathcal{N}_{\mathrm{EB}}$; consequently $L_S(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = Q(\mathcal{N}_1)$ whenever $L_S^{(u)\infty}(\mathcal{N}_1) = Q(\mathcal{N}_1)$ (including all block-PVM-complement channels).
   - **(c) Strict failure on $Q=0$ anti-degradable channels:** Using Fawzi–Hayden–Sen (2013) metric uncertainty relations and the universal $1\to 2$ cloning reduction $\mathcal{S}_2 \circ \mathcal{C} = \mathcal{D}_{d/(2(d+1))}$, for every $p \in (0, 1)$ and sufficiently large finite $d$,
     $$L_S^{(u)\infty}(\mathcal{E}_p) \ge L_S^{(u)}(\mathcal{E}_p) \ge (1 - p - o_d(1))\log_2 d, \qquad L_S^{(u)\infty}(\mathcal{D}_p) \ge L_S^{(u)}(\mathcal{D}_p) \ge (1 - p - o_d(1))\log_2 d,$$
     $$L_S^{(u)\infty}(\mathcal{S}_2) \ge L_S^{(u)}(\mathcal{S}_2) \ge \left(\tfrac{1}{2} - o_d(1)\right)\log_2 d,$$
     even though $Q(\mathcal{E}_p) = 0$ for $p \ge 1/2$, $Q(\mathcal{D}_p) = 0$ for $p \ge d/(2(d+1))$, and $Q(\mathcal{S}_2) = 0$. Explicit finite dimensions witnessing $L_S^{(u)} > 1 > 0 = Q$ are certified. Hence **no converse relying solely on $L_S^{(u)\infty}$ can prove $L_S \le Q$**.

4. **Theorem 4 (Exact Zero-Loss Koashi–Imoto Converse, Pointwise Support-Rank Compression, and Anti-Degradable Coincidence Obstruction):**
   - **(a) Exact zero-loss converse (arbitrary channels & mixed states):** For *any* finite-dimensional channel $\mathcal{N}$ and *any* (possibly mixed) ensemble $\{p_m, \bar\rho_m\}$ on $A^{\otimes n}$ with zero Holevo loss $I(M; B^n) = I(M; A^n)$, Petz sufficiency and the Koashi–Imoto structure theorem imply
     $$I(M; B^n) - I_{\mathrm{acc}}(M; A^n) \;\le\; n\, Q_0(\mathcal{N}) \;\le\; n\, Q(\mathcal{N}).$$
     Since every strong locking code automatically satisfies $\frac{1}{n}[I(M; A^n) - I(M; B^n)] \to 0$, PC-90228 reduces sharply to whether this zero-loss Koashi–Imoto bound stabilizes under sublinear ($o(n)$) Holevo loss.
   - **(b) Exact pointwise support-rank compression:** Under PC-90228's pointwise posterior criterion $\frac{1}{2}\sum_m |p(m|y) - 1/M_n| \le \varepsilon_n$, if $r_{(1)} \le \dots \le r_{(M_n)}$ are the sorted ranks of $\bar\rho_m = K_n^{-1}\sum_k \rho_{m,k}$, then
     $$\mathrm{rank}(\bar\rho) \;\le\; \sum_{j=1}^{\lfloor \varepsilon_n M_n \rfloor + 1} r_{(j)} \;\le\; (\varepsilon_n M_n + 1)\max_{m}\mathrm{rank}(\bar\rho_m).$$
     Thus every pure-state (or $2^{o(n)}$-rank) strong locking code of rate $R$ is compressed into a subspace of dimension $\le 2^{n(R+o(1))}$.
   - **(c) Anti-degradable two-copy coincidence obstruction:** On any anti-degradable channel $\mathcal{N}$ with symmetric extension $\Lambda: A \to B \otimes B'$, pointwise locking forces every decoding key $k^*$ and message $m^*$ to satisfy
     $$\mathrm{Tr}\!\left((D_{m^*|k^*} \otimes D_{m^*|k^*})\,\Lambda^{\otimes n}(\bar\rho)\right) \;\ge\; \frac{1 - 2\varepsilon_{m^*,k^*}}{K_n(1 + \varepsilon_n M_n)},$$
     and summed over $m^*$, $\Pr[Y_1(k^*) = Y_2(k^*)] \ge \frac{1 - 2\varepsilon_{k^*}}{K_n(\varepsilon_n + 1/M_n)} \gg \frac{1}{K_n}$, forcing $2^{-o(n)}$ wrong-key decoder coincidences uniformly spread across all $M_n$ messages.

---

## 1. Preliminaries and Conventions

All Hilbert spaces $A, B, E, \dots$ are finite-dimensional; $\mathcal{L}(H)$ denotes linear operators on $H$ and $\mathcal{D}(H) = \{\rho \in \mathcal{L}(H) : \rho \ge 0,\; \mathrm{Tr}(\rho) = 1\}$ the set of density operators. All logarithms $\log \equiv \log_2$ are base $2$ unless $\ln$ is written explicitly. We write:
- von Neumann entropy $S(\rho) = -\mathrm{Tr}(\rho \log_2 \rho)$, Shannon entropy $H(p) = -\sum_i p_i \log_2 p_i$, binary entropy $h_2(t) = -t\log_2 t - (1-t)\log_2(1-t)$;
- quantum relative entropy $D(\rho \| \sigma) = \mathrm{Tr}(\rho(\log_2 \rho - \log_2 \sigma))$ when $\mathrm{supp}(\rho) \subseteq \mathrm{supp}(\sigma)$, and $+\infty$ otherwise;
- for a classical-quantum state $\omega_{XQ} = \sum_x p_x |x\rangle\langle x|_X \otimes \rho_x^Q$, Holevo information $I(X; Q)_\omega = S(\sum_x p_x \rho_x) - \sum_x p_x S(\rho_x) = \sum_x p_x D(\rho_x \| \bar\rho)$ and accessible information $I_{\mathrm{acc}}(X; Q)_\omega = \max_{\{E_y\}} I(X; Y)$, where $p(x,y) = p_x \mathrm{Tr}(E_y \rho_x)$.

### Strong Locking Capacity (PC-90228 / Guha et al. 2014)

Let $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ be a fixed finite-dimensional CPTP map with Stinespring isometry $V: A \to B \otimes E$ and complementary channel $\mathcal{N}^c(\rho) = \mathrm{Tr}_B(V \rho V^\dagger)$. An $(n, M_n, K_n, \delta_n, \varepsilon_n)$ **strong locking code** consists of encoding states $\{\rho_{m,k}\}_{m \in [M_n], k \in [K_n]} \subset \mathcal{D}(A^{\otimes n})$ and decoding POVMs $\{D_{m|k}\}_{m \in [M_n]}$ on $B^{\otimes n}$ such that:
1. **Sublinear key:** $\lim_{n\to\infty} \frac{\log_2 K_n}{n} = 0$.
2. **Reliability:** With uniform independent $(M, K) \in [M_n] \times [K_n]$,
   $$\delta_n := 1 - \frac{1}{M_n K_n} \sum_{m=1}^{M_n} \sum_{k=1}^{K_n} \mathrm{Tr}\!\left[D_{m|k}\, \mathcal{N}^{\otimes n}(\rho_{m,k})\right] \longrightarrow 0.$$
3. **Pointwise strong locking:** Putting $\bar\rho_m := K_n^{-1}\sum_{k=1}^{K_n} \rho_{m,k}$ and $\bar\rho := M_n^{-1}\sum_{m=1}^{M_n} \bar\rho_m$, for every POVM $\{E_y\}$ on $A^{\otimes n}$ and every outcome $y$ with $\sum_j \mathrm{Tr}(E_y \bar\rho_j) > 0$, the posterior $p(m|y) = \mathrm{Tr}(E_y \bar\rho_m) / \sum_{j=1}^{M_n} \mathrm{Tr}(E_y \bar\rho_j)$ satisfies
   $$\frac{1}{2} \sum_{m=1}^{M_n} \left| p(m|y) - \frac{1}{M_n} \right| \le \varepsilon_n \longrightarrow 0.$$

The **strong locking capacity** $L_S(\mathcal{N})$ is the supremum of achievable $\liminf_{n\to\infty} n^{-1} \log_2 M_n$.

**Standard consequences (Guha et al. 2014, Remark 5 and Theorem 10):**
- By the Fannes–Audenaert inequality applied to each posterior $p(\cdot|y)$ and averaged over $p(y)$, condition (3) implies
  $$I_{\mathrm{acc}}(M; A^n) \le \varepsilon_n \log_2(M_n - 1) + h_2(\varepsilon_n).$$
- By reliability (2), Fano's inequality, data processing, and sublinear key $H(K) = \log_2 K_n = o(n)$,
  $$(1 - \delta_n)\log_2 M_n - h_2(\delta_n) \le I(M; \hat{M}) \le I(M; B^n K) = I(M; B^n) + I(M; K | B^n) \le I(M; B^n) + \log_2 K_n.$$
- Subtracting yields Guha et al.'s regularized upper bound:
  $$L_S(\mathcal{N}) \le \liminf_{n\to\infty} \frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n}), \qquad L_S^{(u)}(\mathcal{N}) := \max_{\{p_x, \rho_x\} \text{ on } A} \big[ I(X; B) - I_{\mathrm{acc}}(X; A) \big].$$
  (Note that $I_{\mathrm{acc}}(M; A^n) = I_{\mathrm{acc}}(M; B^n E^n)$ since $V^{\otimes n}: A^n \to B^n E^n$ is an isometry.) Moreover, $Q(\mathcal{N}) \le L_S(\mathcal{N}) \le L_W(\mathcal{N}) \le C(\mathcal{N})$.

---

## 2. Theorem 1: Exact Strong Locking Capacity of Block-PVM-Complement Channels

### Definition (Block-PVM-Complement Channel)
A finite-dimensional channel $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ is a **block-PVM-complement channel** if its complementary channel $\mathcal{N}^c: \mathcal{L}(A) \to \mathcal{L}(E)$ has the form
$$\mathcal{N}^c(\rho) = \sum_{x=1}^k \mathrm{Tr}(\Pi_x \rho)\, \rho_x^E,$$
where $\{\Pi_x\}_{x=1}^k$ is an orthogonal projection-valued measure (PVM) on $A$ ($\Pi_x = \Pi_x^\dagger = \Pi_x^2$, $\Pi_x \Pi_y = \delta_{xy}\Pi_x$, $\sum_{x=1}^k \Pi_x = I_A$) with block dimensions $d_x := \mathrm{rank}(\Pi_x) \ge 1$, and $\{\rho_x^E\}_{x=1}^k \subset \mathcal{D}(E)$ are arbitrary (possibly mixed) density operators.

Special cases include:
- All **generalized Schur multipliers / complements of cq-channels** ($d_x = 1$ for all $x$, $\Pi_x = |x\rangle\langle x|$), including every diagonal/dephasing channel $\Delta_p$ and Winter's entire family of MUB Hadamard channels $\mathcal{N}_{\mathrm{MUB},d}$;
- All **coherent block-dephasing / decoherence-free-subspace channels** $\mathcal{N}(\rho) = \sum_{x,y=1}^k C_{xy}\,\Pi_x \rho \Pi_y$ ($C \succeq 0$, $C_{xx} = 1$, corresponding to pure $\rho_x^E = |\phi_x\rangle\langle\phi_x|$ with $\langle\phi_y|\phi_x\rangle = C_{xy}$);
- All **noiseless channels** ($k=1, \Pi_1 = I_A$) and all **orthogonal-PVM classical/hybrid direct-sum channels** $\bigoplus_{x=1}^k \mathrm{id}_{d_x}$ and $\mathrm{id}_d \otimes \overline{\mathrm{id}}_D$.

### Theorem 1
Let $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ be any finite-dimensional block-PVM-complement channel as defined above. Then $\mathcal{N}$ is degradable, and for every $n \ge 1$,
$$\frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n}) = L_S^{(u)}(\mathcal{N}) = Q^{(1)}(\mathcal{N}) = Q(\mathcal{N}) = P(\mathcal{N}) = \max_{(q_x)} \left[ S(X \mid E)_{\omega_q} + \sum_{x=1}^k q_x \log_2 d_x \right],$$
where $\omega_q := \sum_{x=1}^k q_x |x\rangle\langle x|_X \otimes \rho_x^E$. Consequently,
$$L_S(\mathcal{N}) = Q(\mathcal{N}) = P(\mathcal{N}),$$
and this equality holds even under the weaker accessible-information security criterion $n^{-1} I_{\mathrm{acc}}(M; A^n) \to 0$.

### Proof

**Step 1 (Canonical Stinespring dilation and degradability).**
For each $x \in \{1,\dots,k\}$, choose a purification $|\psi_x\rangle_{B_2 E}$ of $\rho_x^E$ on an ancilla $B_2$ of dimension $\dim E$, so $\rho_x^E = \mathrm{Tr}_{B_2}(|\psi_x\rangle\langle\psi_x|)$ and $\sigma_x^{B_2} := \mathrm{Tr}_E(|\psi_x\rangle\langle\psi_x|)$ satisfies $S(\sigma_x^{B_2}) = S(\rho_x^E)$. Set $B_1 := A$, $\widetilde{B} := B_1 \otimes B_2$, and define $V: A \to \widetilde{B} \otimes E$ by
$$V|\alpha\rangle := \sum_{x=1}^k (\Pi_x |\alpha\rangle)_{B_1} \otimes |\psi_x\rangle_{B_2 E}.$$
Since $\Pi_y \Pi_x = \delta_{xy}\Pi_x$ and $\langle\psi_x|\psi_x\rangle = 1$, we have
$$V^\dagger V = \sum_{x,y=1}^k \Pi_y \Pi_x \langle\psi_y|\psi_x\rangle = \sum_{x=1}^k \Pi_x = I_A,$$
so $V$ is an isometry. Moreover, for any $\rho \in \mathcal{L}(A)$,
$$\mathrm{Tr}_{B_1 B_2}(V \rho V^\dagger) = \sum_{x,y=1}^k \mathrm{Tr}(\Pi_x \rho \Pi_y)\,\mathrm{Tr}_{B_2}(|\psi_x\rangle\langle\psi_y|) = \sum_{x=1}^k \mathrm{Tr}(\Pi_x \rho)\,\rho_x^E = \mathcal{N}^c(\rho).$$
Define the canonical channel $\widetilde{\mathcal{N}}(\rho) := \mathrm{Tr}_E(V \rho V^\dagger) = \sum_{x,y=1}^k (\Pi_x \rho \Pi_y)_{B_1} \otimes \mathrm{Tr}_E(|\psi_x\rangle\langle\psi_y|)_{B_2}$. By Stinespring's theorem (uniqueness of minimal dilations up to an isometry on the output space), $\mathcal{N}$ and $\widetilde{\mathcal{N}}$ are isometrically equivalent, so $S(\mathcal{N}^{\otimes n}(\rho)) = S(\widetilde{\mathcal{N}}^{\otimes n}(\rho))$ for all $\rho \in \mathcal{D}(A^{\otimes n})$, and $L_S, L_S^{(u)}, Q, P$ are identical for $\mathcal{N}$ and $\widetilde{\mathcal{N}}$.

Furthermore, the map $\mathcal{D}_{\mathrm{deg}}(\tau) := \sum_{x=1}^k \mathrm{Tr}((\Pi_x \otimes I_{B_2})\tau)\,\rho_x^E$ is CPTP and satisfies $\mathcal{D}_{\mathrm{deg}} \circ \widetilde{\mathcal{N}} = \mathcal{N}^c$, so $\mathcal{N}$ is degradable. By Devetak–Shor (2005) and Smith (2008), degradability implies $Q(\mathcal{N}) = P(\mathcal{N}) = Q^{(1)}(\mathcal{N}) = \max_{\tau \in \mathcal{D}(A)}[S(\widetilde{\mathcal{N}}(\tau)) - S(\mathcal{N}^c(\tau))]$.

**Step 2 (Block pinching and relative-entropy identity).**
Define the orthogonal block-pinching channel on $\widetilde{B}$:
$$\mathcal{P}_{\widetilde{B}}(\tau) := \sum_{x=1}^k (\Pi_x \otimes I_{B_2})\,\tau\,(\Pi_x \otimes I_{B_2}).$$
For $n$ uses, let $x^n = (x_1,\dots,x_n) \in [k]^n$, $\Pi_{x^n} := \Pi_{x_1} \otimes \cdots \otimes \Pi_{x_n}$, $d_{x^n} := \mathrm{rank}(\Pi_{x^n}) = \prod_{t=1}^n d_{x_t}$, and $\sigma_{x^n}^{B_2^n} := \bigotimes_{t=1}^n \sigma_{x_t}^{B_2}$. For any $\rho \in \mathcal{D}(A^{\otimes n})$, putting $q(x^n) := \mathrm{Tr}(\Pi_{x^n}\rho)$ and $\rho_{x^n} := q(x^n)^{-1}\Pi_{x^n}\rho\Pi_{x^n}$ (when $q(x^n) > 0$), we have the exact block-diagonal output
$$\mathcal{P}_{\widetilde{B}}^{\otimes n}\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\rho)\right) = \bigoplus_{x^n} q(x^n)\, \rho_{x^n}^{B_1^n} \otimes \sigma_{x^n}^{B_2^n},$$
whose von Neumann entropy is
$$S\!\left(\mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\rho))\right) = H(q) + \sum_{x^n} q(x^n)\!\left[ S(\rho_{x^n}) + S(\sigma_{x^n}^{B_2^n}) \right]. \tag{1.1}$$

Also recall that for any finite orthogonal pinching $\mathcal{P}(\tau) = \sum_a P_a \tau P_a$ and any density operator $\tau$, we have $\mathrm{supp}(\tau) \subseteq \mathrm{supp}(\mathcal{P}(\tau))$ (since $\langle v|\mathcal{P}(\tau)|v\rangle = 0 \implies \|\sqrt{\tau} P_a|v\rangle\|^2 = 0\;\forall a \implies \sqrt{\tau}|v\rangle = \sum_a \sqrt{\tau} P_a|v\rangle = 0$), and $\mathcal{P}^\dagger(\log_2 \mathcal{P}(\tau)) = \log_2 \mathcal{P}(\tau)$, whence
$$D\big(\tau \,\big\|\, \mathcal{P}(\tau)\big) = -S(\tau) - \mathrm{Tr}\!\left(\tau \log_2 \mathcal{P}(\tau)\right) = -S(\tau) - \mathrm{Tr}\!\left(\mathcal{P}(\tau)\log_2 \mathcal{P}(\tau)\right) = S(\mathcal{P}(\tau)) - S(\tau) \ge 0. \tag{1.2}$$

**Step 3 (Bounding $I(M; \widetilde{B}^n) - I_{\mathrm{acc}}(M; A^n)$ by a convex functional).**
Let $\{p_m, \rho_m\}$ be an arbitrary ensemble on $A^{\otimes n}$ with average state $\bar\rho = \sum_m p_m \rho_m$. Let Eve measure $A^{\otimes n}$ with the projective measurement $\{\Pi_{x^n}\}$, producing classical random variable $X^n$ with conditionals $q_m(x^n) = \mathrm{Tr}(\Pi_{x^n}\rho_m)$ and marginal $\bar{q}(x^n) = \mathrm{Tr}(\Pi_{x^n}\bar\rho) = \sum_m p_m q_m(x^n)$. Then $I_{\mathrm{acc}}(M; A^n) \ge I(M; X^n)$.

Split the difference into two brackets:
$$I(M; \widetilde{B}^n) - I(M; X^n) = \underbrace{\Big[I(M; \widetilde{B}^n) - I\big(M; \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{B}^n)\big)\Big]}_{(\mathrm{I})} + \underbrace{\Big[I\big(M; \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{B}^n)\big) - I(M; X^n)\Big]}_{(\mathrm{II})}.$$
By (1.2), bracket (I) equals
$$(\mathrm{I}) = -D\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\bar\rho) \,\Big\|\, \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\bar\rho))\right) + \sum_m p_m\, D\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\rho_m) \,\Big\|\, \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\rho_m))\right) \le \sum_m p_m\, D\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\rho_m) \,\Big\|\, \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\rho_m))\right).$$
By (1.1), the $\sum_{x^n} \bar{q}(x^n) S(\sigma_{x^n}^{B_2^n}) = \sum_m p_m \sum_{x^n} q_m(x^n) S(\sigma_{x^n}^{B_2^n})$ terms cancel identically in bracket (II), leaving
$$(\mathrm{II}) = \sum_{x^n} \bar{q}(x^n) S(\bar\rho_{x^n}) - \sum_m p_m \sum_{x^n} q_m(x^n) S(\rho_{m,x^n}) \le \sum_{x^n} \bar{q}(x^n) \log_2 d_{x^n} = \sum_m p_m \sum_{x^n} q_m(x^n) \log_2 d_{x^n},$$
since $S(\rho_{m,x^n}) \ge 0$ and $\bar\rho_{x^n}$ is supported on $\mathrm{im}(\Pi_{x^n})$ of dimension $d_{x^n}$.

Adding (I) and (II) gives
$$I(M; \widetilde{B}^n) - I_{\mathrm{acc}}(M; A^n) \le \sum_m p_m\, f_n(\rho_m),$$
where for $\rho \in \mathcal{D}(A^{\otimes n})$,
$$f_n(\rho) := D\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\rho) \,\Big\|\, \mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\rho))\right) + \sum_{x^n} \mathrm{Tr}(\Pi_{x^n}\rho)\,\log_2 d_{x^n}.$$

**Step 4 (Convexity reduction to pure states and SSA single-letterization).**
Because $\widetilde{\mathcal{N}}^{\otimes n}$ and $\mathcal{P}_{\widetilde{B}}^{\otimes n}\circ\widetilde{\mathcal{N}}^{\otimes n}$ are linear CPTP maps, joint convexity of quantum relative entropy implies that the first term of $f_n(\rho)$ is convex in $\rho$. The second term is linear in $\rho$. Hence $f_n$ is convex on $\mathcal{D}(A^{\otimes n})$, so its maximum is attained at a pure state $\rho = |\psi\rangle\langle\psi| \in \mathcal{D}(A^{\otimes n})$.

Fix any unit vector $|\psi\rangle \in A^{\otimes n}$, and let $q(x^n) := \|\Pi_{x^n}|\psi\rangle\|^2$. For each $x^n$ with $q(x^n) > 0$, the projected state $\psi_{x^n} = q(x^n)^{-1}\Pi_{x^n}|\psi\rangle\langle\psi|\Pi_{x^n}$ is pure, so $S(\psi_{x^n}) = 0$. Using (1.1), (1.2), and $S(\sigma_{x_t}^{B_2}) = S(\rho_{x_t}^E)$,
$$S\!\left(\mathcal{P}_{\widetilde{B}}^{\otimes n}(\widetilde{\mathcal{N}}^{\otimes n}(\psi))\right) = H(q) + \sum_{x^n} q(x^n) S(\rho_{x^n}^{E^n}) = S(X^n E^n)_\omega,$$
where $\omega_{X^n E^n} := \sum_{x^n} q(x^n) |x^n\rangle\langle x^n|_{X^n} \otimes \rho_{x^n}^{E^n}$. Meanwhile, since $|\psi\rangle$ is pure and $V^{\otimes n}$ is an isometry,
$$S\!\left(\widetilde{\mathcal{N}}^{\otimes n}(\psi)\right) = S\!\left((\mathcal{N}^c)^{\otimes n}(\psi)\right) = S\!\left(\sum_{x^n} q(x^n)\rho_{x^n}^{E^n}\right) = S(E^n)_\omega.$$
Therefore,
$$f_n(|\psi\rangle\langle\psi|) = S(X^n E^n)_\omega - S(E^n)_\omega + \sum_{x^n} q(x^n)\log_2 d_{x^n} = S(X^n \mid E^n)_\omega + \sum_{t=1}^n \sum_{x=1}^k q_t(x)\log_2 d_x,$$
where $q_t$ is the $t$-th marginal of $q$. By strong subadditivity of von Neumann entropy (Lieb–Ruskai 1973), $S(X^n \mid E^n)_\omega \le \sum_{t=1}^n S(X_t \mid E_t)_\omega$. Thus
$$f_n(|\psi\rangle\langle\psi|) \le \sum_{t=1}^n \left[ S(X_t \mid E_t)_{\omega_{q_t}} + \sum_{x=1}^k q_t(x)\log_2 d_x \right]. \tag{1.3}$$

For any probability distribution $q = (q_1,\dots,q_k)$, define the block-maximally-mixed input state $\tau_q := \sum_{x=1}^k q_x \frac{\Pi_x}{d_x} \in \mathcal{D}(A)$. Direct evaluation gives $\widetilde{\mathcal{N}}(\tau_q) = \bigoplus_{x=1}^k q_x \frac{\Pi_x}{d_x} \otimes \sigma_x^{B_2}$ and $\mathcal{N}^c(\tau_q) = \sum_{x=1}^k q_x \rho_x^E$, so
$$I_c(\tau_q, \widetilde{\mathcal{N}}) = S(\widetilde{\mathcal{N}}(\tau_q)) - S(\mathcal{N}^c(\tau_q)) = H(q) + \sum_{x=1}^k q_x\big(\log_2 d_x + S(\rho_x^E)\big) - S(E)_{\omega_q} = S(X \mid E)_{\omega_q} + \sum_{x=1}^k q_x \log_2 d_x.$$
Hence every summand in (1.3) is at most $Q^{(1)}(\mathcal{N}) = Q(\mathcal{N})$, proving $L_S^{(u)}(\mathcal{N}^{\otimes n}) \le n\,Q(\mathcal{N})$ for all $n \ge 1$. Combined with Guha et al.'s lower bound $Q(\mathcal{N}) \le L_S(\mathcal{N})$ and upper bound $L_S(\mathcal{N}) \le \liminf_{n\to\infty} n^{-1} L_S^{(u)}(\mathcal{N}^{\otimes n})$, plus superadditivity $L_S^{(u)}(\mathcal{N}) \le n^{-1} L_S^{(u)}(\mathcal{N}^{\otimes n})$ (Theorem 3a below), we conclude
$$Q(\mathcal{N}) \le L_S(\mathcal{N}) \le \lim_{n\to\infty} \frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n}) \le Q^{(1)}(\mathcal{N}) = Q(\mathcal{N}). \qquad \square$$

### Corollary 1.1 (Dephasing Channels and Unbounded $L_S \ll L_W$ Separation)
1. For the qubit dephasing channel $\Delta_p(\rho) = (1-p)\rho + p Z\rho Z$ ($p \in [0, 1/2]$), $L_S(\Delta_p) = Q(\Delta_p) = 1 - h_2(p) < 1 = C(\Delta_p)$ for all $p \in (0, 1/2]$.
2. Let $\mathcal{N}_{\mathrm{MUB},d}$ ($d \ge 2$) be Winter's Hadamard channel (`arXiv:1403.6361`, Example 9) with $\dim A = \dim B = 2d$, $\dim E = d$, and cq-complement $\mathcal{N}_{\mathrm{MUB},d}^c(|b,i\rangle\langle b',i'|) = \delta_{bb'}\delta_{ii'} |v_{b,i}\rangle\langle v_{b,i}|$, where $\{|v_{0,i}\rangle\}$ and $\{|v_{1,i}\rangle\}$ are the $Z$ and $X$ (discrete Fourier) eigenbases of $\mathbb{C}^d$. Winter proved $Q(\mathcal{N}_{\mathrm{MUB},d}) = P(\mathcal{N}_{\mathrm{MUB},d}) = 1$ and $L_W(\mathcal{N}_{\mathrm{MUB},d}) = 1 + \frac{1}{2}\log_2 d$. By Theorem 1,
   $$L_S(\mathcal{N}_{\mathrm{MUB},d}) = 1 \;\ll\; 1 + \tfrac{1}{2}\log_2 d = L_W(\mathcal{N}_{\mathrm{MUB},d}).$$

---

## 3. Theorem 2: No-Go for Pure Product-State & Bounded-Block-Entanglement Strong Locking

In Lupo and Lloyd (`arXiv:1410.4748`, 2015), strong locking protocols using separable (product-state) encodings were constructed with a linear key rate $r_K \approx \max\{1 - \log_2(1 + 1/d), \log_2 d - R\}$ bits per channel use, and Section 7 explicitly left open whether this linear key consumption is fundamental or merely an artifact of their proof technique. Theorem 2 proves that a strictly positive linear key rate is *universally necessary* for *every* pure product-state strong locking protocol on *every* quantum channel (including the noiseless channel), and in particular rules out any positive strong locking rate with sublinear key for pure product states or constant-block-length entangled states.

### Lemma 2.1 (Explicit Finite IC-POVM and Frobenius Lower Bound)
For every integer $d \ge 2$, define the collection $\mathcal{M} = \{M_y\}_{y=1}^{L}$ of $L = d(2d - 1)$ rank-one positive operators on $\mathbb{C}^d$ by:
- $M_a := \frac{1}{2d-1} |a\rangle\langle a|$ for $1 \le a \le d$;
- $M_{\pm, ab} := \frac{1}{2d-1} |\pm_{ab}\rangle\langle\pm_{ab}|$ and $M_{\pm i, ab} := \frac{1}{2d-1} |\pm i_{ab}\rangle\langle\pm i_{ab}|$ for $1 \le a < b \le d$, where $|\pm_{ab}\rangle := \frac{|a\rangle \pm |b\rangle}{\sqrt{2}}$ and $|\pm i_{ab}\rangle := \frac{|a\rangle \pm i|b\rangle}{\sqrt{2}}$.

Then:
1. $\mathcal{M}$ is a valid POVM ($\sum_{y=1}^L M_y = I_d$, $M_y \ge 0$).
2. For every Hermitian operator $\Delta \in \mathcal{L}(\mathbb{C}^d)$, writing $\mathcal{M}(\Delta)_y := \mathrm{Tr}(M_y \Delta)$,
   $$\|\mathcal{M}(\Delta)\|_1 := \sum_{y=1}^L |\mathrm{Tr}(M_y \Delta)| \;\ge\; \frac{1}{2d - 1} \|\Delta\|_2,$$
   where $\|\Delta\|_2 = \sqrt{\mathrm{Tr}(\Delta^2)}$ is the Hilbert–Schmidt norm.
3. For every pure-state ensemble $\{p_x, |\psi_x\rangle\langle\psi_x|\}$ on $\mathbb{C}^d$ with average state $\sigma = \sum_x p_x |\psi_x\rangle\langle\psi_x|$, letting $Y$ be the outcome of measuring $\mathcal{M}$ on $A$,
   $$I(X; Y) \;\ge\; \frac{1}{2\ln 2 \cdot (2d - 1)^2} \big(1 - \mathrm{Tr}(\sigma^2)\big). \tag{2.1}$$

#### Proof of Lemma 2.1
1. For each $1 \le a < b \le d$, $|+_{ab}\rangle\langle +_{ab}| + |-_{ab}\rangle\langle -_{ab}| = |a\rangle\langle a| + |b\rangle\langle b|$ and $|+i_{ab}\rangle\langle +i_{ab}| + |-i_{ab}\rangle\langle -i_{ab}| = |a\rangle\langle a| + |b\rangle\langle b|$. Summing over all $a < b$ counts each $|a\rangle\langle a|$ exactly $2(d-1)$ times, so $\sum_{y=1}^L M_y = \frac{1 + 2(d-1)}{2d-1} I_d = I_d$.
2. For any Hermitian $\Delta$ and $a < b$, direct expansion gives
   $$\langle +_{ab}|\Delta|+_{ab}\rangle - \langle -_{ab}|\Delta|-_{ab}\rangle = 2\,\mathrm{Re}(\Delta_{ab}), \qquad \langle -i_{ab}|\Delta|-i_{ab}\rangle - \langle +i_{ab}|\Delta|+i_{ab}\rangle = 2\,\mathrm{Im}(\Delta_{ab}).$$
   Using $|u| + |v| \ge |u - v|$ on each complementary pair and $|\mathrm{Re}(z)| + |\mathrm{Im}(z)| \ge |z|$,
   $$\|\mathcal{M}(\Delta)\|_1 \ge \frac{1}{2d-1}\!\left(\sum_{a=1}^d |\Delta_{aa}| + \sum_{a<b} 2\big(|\mathrm{Re}(\Delta_{ab})| + |\mathrm{Im}(\Delta_{ab})|\big)\right) \ge \frac{1}{2d-1}\sum_{a,b=1}^d |\Delta_{ab}| \ge \frac{1}{2d-1}\|\Delta\|_2.$$
3. Let $\psi_x := |\psi_x\rangle\langle\psi_x|$. By Pinsker's inequality $D(p \| q) \ge \frac{1}{2\ln 2}\|p - q\|_1^2$ (in bits, with $\|p-q\|_1 = \sum_y |p_y - q_y|$) and Part 2,
   $$I(X; Y) = \sum_x p_x D\big(\mathcal{M}(\psi_x) \,\big\|\, \mathcal{M}(\sigma)\big) \ge \frac{1}{2\ln 2}\sum_x p_x \|\mathcal{M}(\psi_x - \sigma)\|_1^2 \ge \frac{1}{2\ln 2\cdot(2d-1)^2}\sum_x p_x \|\psi_x - \sigma\|_2^2.$$
   Finally, since $\mathrm{Tr}(\psi_x^2) = 1$ and $\sum_x p_x \psi_x = \sigma$,
   $$\sum_x p_x \|\psi_x - \sigma\|_2^2 = \sum_x p_x \big(\mathrm{Tr}(\psi_x^2) - 2\mathrm{Tr}(\psi_x\sigma) + \mathrm{Tr}(\sigma^2)\big) = 1 - \mathrm{Tr}(\sigma^2). \qquad \square$$

### Lemma 2.2 (Single-Copy Entropy vs. Linear Entropy)
For any $d \ge 2$, define $\phi_d(\delta) := h_2(\delta) + \delta \log_2(d - 1)$ on $\delta \in [0, 1 - 1/d]$. Then $\phi_d$ is continuous, concave, and strictly increasing on $[0, 1 - 1/d]$ with $\phi_d(0) = 0$ and $\phi_d(1 - 1/d) = \log_2 d$. For every $\sigma \in \mathcal{D}(\mathbb{C}^d)$,
$$S(\sigma) \;\le\; \phi_d\!\big(1 - \mathrm{Tr}(\sigma^2)\big). \tag{2.2}$$

#### Proof of Lemma 2.2
On $(0, 1 - 1/d)$, $\phi_d'(\delta) = \log_2\!\frac{(d-1)(1-\delta)}{\delta} > 0$ and $\phi_d''(\delta) = -\frac{1}{\ln 2 \cdot \delta(1-\delta)} < 0$, confirming strict monotonicity and concavity. Let $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_d \ge 0$ be the eigenvalues of $\sigma$, and set $q := 1 - \lambda_1 \in [0, 1 - 1/d]$ and $\delta := 1 - \mathrm{Tr}(\sigma^2) \in [0, 1 - 1/d]$. Since $\mathrm{Tr}(\sigma^2) = \sum_{i=1}^d \lambda_i^2 \le \lambda_1 \sum_{i=1}^d \lambda_i = \lambda_1$, we have $q \le \delta$. Grouping the remaining $d - 1$ eigenvalues of sum $q$ yields $S(\sigma) = h_2(q) + q H(\lambda_2/q,\dots,\lambda_d/q) \le h_2(q) + q \log_2(d - 1) = \phi_d(q) \le \phi_d(\delta)$. $\square$

### Theorem 2 (Pure Product-State Strong Locking Converse and Linear Key Lower Bound)
Let $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ be any finite-dimensional quantum channel with $d = \dim A \ge 2$. Consider any sequence of codes on $\mathcal{N}^{\otimes n}$ with $M_n$ equiprobable messages, $K_n$ independent equiprobable keys, vanishing decoding error $\delta_n \to 0$, and vanishing accessible information rate $\frac{1}{n} I_{\mathrm{acc}}(M; A^n) \to 0$ (in particular, any strong locking sequence with $\varepsilon_n \to 0$). Suppose each codeword $\rho_{m,k} \in \mathcal{D}(A^{\otimes n})$ is a mixture of at most $L_n$ pure product states
$$\rho_{m,k} = \sum_{r=1}^{L_n} p(r \mid m, k) \bigotimes_{j=1}^n |v_{m,k,r,j}\rangle\langle v_{m,k,r,j}|, \qquad \lim_{n\to\infty}\frac{\log_2 L_n}{n} = 0$$
(in particular $L_n = 1$ for pure product states). Put $R := \liminf_{n\to\infty} n^{-1}\log_2 M_n$ and $r_K := \liminf_{n\to\infty} n^{-1}\log_2 K_n$. Then
$$R \;\le\; r_K + \phi_d\!\left(\min\!\left\{1 - \frac{1}{d},\; 2\ln 2 \cdot (2d - 1)^2\, r_K\right\}\right). \tag{2.3}$$
In particular:
1. If $r_K = 0$ (sublinear key), then $R = 0$.
2. For any $R > 0$, a strictly positive linear key rate $r_K > 0$ is mandatory.
3. **Bounded-block-entanglement corollary:** More generally, if for a fixed constant block size $b \ge 1$ each $\rho_{m,k}$ is a mixture of at most $L_n = 2^{o(n)}$ pure states that are product across the $\lfloor n/b \rfloor$ blocks of $A^{\otimes b}$ (with arbitrary entanglement inside each $b$-use block), then $r_K = 0 \implies R = 0$.

#### Proof of Theorem 2
Fix $n$, and let $X := (M, K, R_{\mathrm{mix}})$ denote the classical triple with distribution $p(m,k,r) = (M_n K_n)^{-1} p(r|m,k)$ and corresponding pure product state $|\psi_x\rangle = \bigotimes_{j=1}^n |v_{x,j}\rangle \in A^{\otimes n}$. Let $\mathcal{M}$ be the $L$-outcome IC-POVM of Lemma 2.1 on $A = \mathbb{C}^d$, viewed as a qc-channel $\mathcal{M}(\rho) = \sum_{y=1}^L \mathrm{Tr}(M_y \rho)|y\rangle\langle y|_Y$.

**Step 1 (Reliability lower bound on $I(X; A^n)$).**
By data processing (tracing out $R_{\mathrm{mix}}$ and applying $\mathcal{N}^{\otimes n}$), independence of $M$ and $K$, and Fano's inequality on Bob's decoder $\hat{M}$ with error $\delta_n$,
$$I(X; A^n) \ge I(M, K; A^n) \ge I(M; A^n \mid K) \ge I(M; B^n \mid K) = I(M; B^n K) \ge I(M; \hat{M}) \ge (1 - \delta_n)\log_2 M_n - h_2(\delta_n). \tag{2.4}$$

**Step 2 (Security upper bound on $I(X; Y^n)$).**
Let $Y^n = (Y_1,\dots,Y_n)$ be the outcome of Eve's product measurement $\mathcal{M}^{\otimes n}$ on $A^{\otimes n}$. By the chain rule for classical mutual information,
$$I(X; Y^n) = I(M; Y^n) + I(K, R_{\mathrm{mix}}; Y^n \mid M) \le I_{\mathrm{acc}}(M; A^n) + H(K, R_{\mathrm{mix}} \mid M) \le I_{\mathrm{acc}}(M; A^n) + \log_2 K_n + \log_2 L_n. \tag{2.5}$$

**Step 3 (Coupled-state chain-rule inequality).**
Because $X$ is classical, we may form the finite-dimensional tripartite c-q-c state on $X \otimes A^n \otimes Y^n$:
$$\Omega_{X A^n Y^n} := \sum_x p_x\, |x\rangle\langle x|_X \otimes |\psi_x\rangle\langle\psi_x|_{A^n} \otimes \mathcal{M}^{\otimes n}(|\psi_x\rangle\langle\psi_x|)_{Y^n}.$$
Its marginals $\Omega_{X A^n}$ and $\Omega_{X Y^n}$ coincide identically with the actual input ensemble and Eve's measurement joint distribution, respectively. By data processing ($I(X; A^n)_\Omega \le I(X; A^n Y^n)_\Omega$), the chain rule, and purity of $A^n$ conditioned on classical $(X, Y^n)$ ($S(A^n \mid X Y^n)_\Omega = 0$),
$$I(X; A^n)_\Omega - I(X; Y^n)_\Omega \le I(X; A^n \mid Y^n)_\Omega = S(A^n \mid Y^n)_\Omega.$$
Applying subadditivity of von Neumann entropy to each conditional state $\Omega_{A^n | Y^n = y^n}$, averaging over $y^n$, and then using strong subadditivity (conditioning reduces entropy: $S(A_j \mid Y^n) \le S(A_j \mid Y_{<j})$ where $Y_{<j} := (Y_1,\dots,Y_{j-1})$), we obtain
$$I(X; A^n) - I(X; Y^n) \le \sum_{j=1}^n S(A_j \mid Y^n)_\Omega \le \sum_{j=1}^n S(A_j \mid Y_{<j})_\Omega = \sum_{j=1}^n \sum_{y_{<j}} p(y_{<j})\, S\!\left(\bar\rho_{j | y_{<j}}\right), \tag{2.6}$$
where $\bar\rho_{j | y_{<j}} := \sum_x p(x \mid y_{<j})\, |v_{x,j}\rangle\langle v_{x,j}|$.

**Step 4 (Product conditional independence and Jensen's inequality).**
Crucially, because $|\psi_x\rangle = \bigotimes_{t=1}^n |v_{x,t}\rangle$ is a product state, the conditional distribution $p(y_1,\dots,y_n \mid x) = \prod_{t=1}^n \mathrm{Tr}(M_{y_t} |v_{x,t}\rangle\langle v_{x,t}|)$ factorizes across sites. Hence, conditioned on any prefix $Y_{<j} = y_{<j}$ with $p(y_{<j}) > 0$, the random variable $Y_j$ is generated by applying $\mathcal{M}$ to the pure-state ensemble $\{p(x \mid y_{<j}),\, |v_{x,j}\rangle\langle v_{x,j}|\}$ whose average state is precisely $\bar\rho_{j | y_{<j}}$.

Set $\delta_{j, y_{<j}} := 1 - \mathrm{Tr}(\bar\rho_{j | y_{<j}}^2) \in [0, 1 - 1/d]$ and $\bar\delta_n := \frac{1}{n}\sum_{j=1}^n \sum_{y_{<j}} p(y_{<j})\,\delta_{j, y_{<j}} \in [0, 1 - 1/d]$. Applying Lemma 2.1 (Eq. 2.1) to every $(j, y_{<j})$ and summing via the chain rule $I(X; Y^n) = \sum_{j=1}^n I(X; Y_j \mid Y_{<j})$ gives
$$\frac{1}{n} I(X; Y^n) \;\ge\; \frac{\bar\delta_n}{2\ln 2 \cdot (2d - 1)^2}, \qquad \text{so} \qquad \bar\delta_n \;\le\; \min\!\left\{1 - \frac{1}{d},\; 2\ln 2\cdot(2d-1)^2 \cdot \frac{I(X; Y^n)}{n}\right\}. \tag{2.7}$$
Meanwhile, applying Lemma 2.2 (Eq. 2.2) to every term in (2.6) and then Jensen's inequality to the concave function $\phi_d$ gives
$$\frac{I(X; A^n) - I(X; Y^n)}{n} \;\le\; \frac{1}{n}\sum_{j=1}^n \sum_{y_{<j}} p(y_{<j})\,\phi_d(\delta_{j, y_{<j}}) \;\le\; \phi_d(\bar\delta_n). \tag{2.8}$$
Combining (2.4), (2.5), (2.7), and (2.8) along a subsequence realizing $r_K = \liminf n^{-1}\log_2 K_n$ (using monotonicity and continuity of $\phi_d$ and $\delta_n, n^{-1}I_{\mathrm{acc}}(M; A^n), n^{-1}\log_2 L_n \to 0$) yields (2.3).

For the bounded-block-entanglement corollary (fixed block size $b \ge 1$), write $n = m b + s$ ($0 \le s < b$). Applying the chain rule to discard the final $s$ systems shifts $I(X; A^n)$ by at most $s \log_2 d = O(1)$, and applying the proof above on $(A^{\otimes b})^{\otimes m}$ (with dimension $D = d^b$) yields $b R \le b r_K + \phi_{d^b}(\min\{1 - d^{-b}, 2\ln 2(2d^b-1)^2 b r_K\})$, hence $r_K = 0 \implies R = 0$. $\square$

---

## 4. Theorem 3: Superadditivity, EB Invariance, and Failure of Guha et al.'s $L_S^{(u)\infty}$

### Theorem 3
Let $L_S^{(u)}(\mathcal{N}) := \max_{\{p_x, \rho_x\} \text{ on } A} [I(X; B) - I_{\mathrm{acc}}(X; A)]$ be Guha et al.'s strong-locking upper-bound functional.

1. **(Superadditivity and existence of regularization):** For any finite-dimensional channels $\mathcal{N}_1, \mathcal{N}_2$,
   $$L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_2) \;\ge\; L_S^{(u)}(\mathcal{N}_1) + L_S^{(u)}(\mathcal{N}_2).$$
   Hence $L_S^{(u)\infty}(\mathcal{N}) := \lim_{n\to\infty}\frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n}) = \sup_{n \ge 1} \frac{1}{n} L_S^{(u)}(\mathcal{N}^{\otimes n})$ exists for every channel $\mathcal{N}$.
2. **(Pre-/post-processing monotonicity and EB invariance):** For any channels $\mathcal{P}, \mathcal{M}$ composable with $\mathcal{N}$,
   $$L_S(\mathcal{M}\circ\mathcal{N}\circ\mathcal{P}) \le L_S(\mathcal{N}), \qquad L_S^{(u)}(\mathcal{M}\circ\mathcal{N}\circ\mathcal{P}) \le L_S^{(u)}(\mathcal{N}).$$
   Moreover, for any channel $\mathcal{N}_1$ and any entanglement-breaking channel $\mathcal{N}_{\mathrm{EB}}$,
   $$L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = L_S^{(u)}(\mathcal{N}_1).$$
   Consequently, whenever $L_S^{(u)\infty}(\mathcal{N}_1) = Q(\mathcal{N}_1)$ (in particular, for every block-PVM-complement channel of Theorem 1), we also have $L_S(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = Q(\mathcal{N}_1) = Q(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}})$.
3. **(Strict failure of $L_S^{(u)\infty}$ on anti-degradable channels with $Q = 0$):**
   Let $\mathcal{E}_p(\rho) = (1-p)\rho + p |e\rangle\langle e|$ be the $d$-dimensional erasure channel, $\mathcal{D}_p(\rho) = (1-p)\rho + p I_d/d$ the $d$-dimensional depolarizing channel, and $\mathcal{S}_2: \mathcal{L}(\mathrm{Sym}^2(\mathbb{C}^d)) \to \mathcal{L}(\mathbb{C}^d)$ the $2$-copy symmetric subspace channel ($\mathcal{S}_2(\rho) = \mathrm{Tr}_2(\rho)$, which is symmetric hence has $Q(\mathcal{S}_2) = P(\mathcal{S}_2) = 0$). For every $p \in (0, 1)$, every $\varepsilon \in (0, 1-p)$, and $d = d_A d_B$ with $d_B = \lceil 9/\varepsilon^2 \rceil$ and $t = \lfloor 1152\,\varepsilon^{-2}\ln(9/\varepsilon) \rfloor + 1$:
   $$L_S^{(u)\infty}(\mathcal{E}_p) \ge L_S^{(u)}(\mathcal{E}_p) \ge (1 - p - \varepsilon)\log_2 d_A - (1 - p)\log_2 t - h_2(\varepsilon), \tag{3.1}$$
   $$L_S^{(u)\infty}(\mathcal{D}_p) \ge L_S^{(u)}(\mathcal{D}_p) \ge (1 - p - \varepsilon)\log_2 d_A - (1 - p)\log_2 t - h_2(p) - h_2(\varepsilon), \tag{3.2}$$
   and for every $\varepsilon \in (0, 1/2)$ and $d_A > t$,
   $$L_S^{(u)\infty}(\mathcal{S}_2) \ge L_S^{(u)}(\mathcal{S}_2) \ge L_S^{(u)}\!\left(\mathcal{D}_{\frac{d}{2(d+1)}}\right) \ge \left(\tfrac{1}{2} - \varepsilon\right)\log_2 d_A - \tfrac{1}{2}\log_2 t - 1 - h_2(\varepsilon). \tag{3.3}$$
   In particular, for $p = 1/2$, $\varepsilon = 1/4$ ($d_B = 144$, $t = 66052$):
   - at $d_A = 2^{40}$: $L_S^{(u)\infty}(\mathcal{E}_{1/2}) \ge 1.1831 > 0 = Q(\mathcal{E}_{1/2})$;
   - at $d_A = 2^{44}$: $L_S^{(u)\infty}(\mathcal{S}_2) \ge L_S^{(u)\infty}(\mathcal{D}_{d/(2(d+1))}) \ge 1.1831 > 0 = Q(\mathcal{S}_2) = Q(\mathcal{D}_{d/(2(d+1))})$.

#### Proof of Theorem 3

**Part 1.** Let $\mathcal{E}_b = \{p_{x_b}, \rho_{x_b}\}$ be an ensemble on $A_b$ achieving $L_S^{(u)}(\mathcal{N}_b)$ ($b=1,2$), with average state $\bar\rho_b$. On the product ensemble $\mathcal{E}_1 \otimes \mathcal{E}_2$, Holevo information is additive: $I(X_1 X_2; B_1 B_2) = I(X_1; B_1) + I(X_2; B_2)$. For the accessible information $I_{\mathrm{acc}}(X_1 X_2; A_1 A_2) = H(X_1 X_2) - S_{\mathrm{acc}}(X_1 X_2 \mid A_1 A_2)$, switch ensemble and POVM via $M_{x_b} := \bar\rho_b^{-1/2} p_{x_b} \rho_{x_b} \bar\rho_b^{-1/2}$ (on $\mathrm{supp}(\bar\rho_b)$), defining qc-channels (hence entanglement-breaking channels) $\mathcal{M}_b$. For any POVM $\{Q_j\}$ on $A_1 A_2$, setting $q_j := \mathrm{Tr}((\bar\rho_1\otimes\bar\rho_2)Q_j)$ and $\sigma_j := q_j^{-1}(\bar\rho_1^{1/2}\otimes\bar\rho_2^{1/2})Q_j(\bar\rho_1^{1/2}\otimes\bar\rho_2^{1/2})$ gives $p(x_1,x_2,j) = q_j \mathrm{Tr}(\sigma_j(M_{x_1}\otimes M_{x_2}))$ and $\sum_j q_j \sigma_j = \bar\rho_1 \otimes \bar\rho_2$. Thus $S_{\mathrm{acc}}(X_1 X_2 \mid A_1 A_2) = \widehat{H}(\mathcal{M}_1 \otimes \mathcal{M}_2 \mid \bar\rho_1 \otimes \bar\rho_2)$, the constrained minimum output entropy. By King (`arXiv:quant-ph/0212057`, Lemma 3; reproduced in Winter `arXiv:1403.6361`, Lemma 6), $\widehat{H}(\mathcal{M}_1 \otimes \mathcal{M}_2 \mid \bar\rho_1 \otimes \bar\rho_2) \ge \widehat{H}(\mathcal{M}_1 \mid \bar\rho_1) + \widehat{H}(\mathcal{M}_2 \mid \bar\rho_2)$ (with equality by product measurements). Hence $I_{\mathrm{acc}}(X_1 X_2; A_1 A_2) = I_{\mathrm{acc}}(X_1; A_1) + I_{\mathrm{acc}}(X_2; A_2)$, proving superadditivity. Since $L_S^{(u)}(\mathcal{N}^{\otimes n}) \le n \log_2 d_B$, Fekete's lemma ensures $\lim_{n\to\infty} n^{-1} L_S^{(u)}(\mathcal{N}^{\otimes n}) = \sup_n n^{-1} L_S^{(u)}(\mathcal{N}^{\otimes n})$.

**Part 2.** For post-processing $\mathcal{M}\circ\mathcal{N}$, Bob's decoding POVM $D_{m|k}$ pulls back to $\mathcal{M}^\dagger(D_{m|k})$ on $B$ (and $I(X; \mathcal{M}(B)) \le I(X; B)$ by data processing). For pre-processing $\mathcal{N}\circ\mathcal{P}$, any code $\{\rho_{m,k}, D_{m|k}\}$ for $\mathcal{N}\circ\mathcal{P}$ yields a code $\{\mathcal{P}^{\otimes n}(\rho_{m,k}), D_{m|k}\}$ for $\mathcal{N}$ with identical Bob decoding error and identical Eve posteriors (since every POVM $\{E_y\}$ on the input of $\mathcal{N}^{\otimes n}$ pulls back to $\{(\mathcal{P}^\dagger)^{\otimes n}(E_y)\}$ on the input of $(\mathcal{N}\circ\mathcal{P})^{\otimes n}$, and $I_{\mathrm{acc}}(X; \mathcal{P}(A')) \le I_{\mathrm{acc}}(X; A')$).

For EB invariance, write $\mathcal{N}_{\mathrm{EB}}(\tau) = \sum_y \mathrm{Tr}(E_y \tau)\,\sigma_y$ for a POVM $\{E_y\}$ on $A_2$ and states $\sigma_y \in \mathcal{D}(B_2)$. Given any ensemble $\{p_x, \rho_x\}$ on $A_1 \otimes A_2$, consider the adaptive joint measurement on $A_1 A_2$ where Eve first measures $\{E_y\}$ on $A_2$ (obtaining outcome $Y = y$ with probability $q_y = \sum_x p_x \mathrm{Tr}((I\otimes E_y)\rho_x)$ and conditional ensemble $\mathcal{E}_y = \{p(x|y), \rho_{x|y}^{A_1}\}$ on $A_1$), and then performs on $A_1$ the optimal POVM achieving $I_{\mathrm{acc}}(X; A_1 \mid Y = y)$. Since this is a valid POVM on $A_1 A_2$,
$$I_{\mathrm{acc}}(X; A_1 A_2) \ge I(X; Y) + \sum_y q_y\, I_{\mathrm{acc}}(X; A_1 \mid Y = y).$$
Meanwhile, since $B_2$ is prepared from $Y$ alone ($Y \mapsto \sigma_y$), data processing gives
$$I(X; B_1 B_2) \le I(X; B_1 Y) = I(X; Y) + \sum_y q_y\, I(X; B_1 \mid Y = y).$$
Subtracting cancels $I(X; Y)$ identically:
$$I(X; B_1 B_2) - I_{\mathrm{acc}}(X; A_1 A_2) \le \sum_y q_y \big[I(X; B_1 \mid Y = y) - I_{\mathrm{acc}}(X; A_1 \mid Y = y)\big] \le L_S^{(u)}(\mathcal{N}_1).$$
The reverse inequality $L_S^{(u)}(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) \ge L_S^{(u)}(\mathcal{N}_1)$ is trivial by fixing a constant input on $A_2$. Applying this to $(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}})^{\otimes n} \cong \mathcal{N}_1^{\otimes n} \otimes \mathcal{N}_{\mathrm{EB}}^{\otimes n}$ (since $\mathcal{N}_{\mathrm{EB}}^{\otimes n}$ is entanglement-breaking) yields $L_S^{(u)\infty}(\mathcal{N}_1 \otimes \mathcal{N}_{\mathrm{EB}}) = L_S^{(u)\infty}(\mathcal{N}_1)$.

**Part 3.** Fix $\varepsilon \in (0, 1)$, $d_B = \lceil 9/\varepsilon^2 \rceil$, $d_A \ge 1$, $d = d_A d_B$, and $t = \lfloor 72 \cdot 16 \ln(9/\varepsilon)/\varepsilon^2 \rfloor + 1 > \frac{72 \cdot 16 \ln(9/\varepsilon)}{\varepsilon^2}$. By Fawzi–Hayden–Sen (`arXiv:1010.3007`, Theorems 3.1 / `thm:existence-ur` with $c = 16$, and `thm:ur-locking`), there exist unitaries $U_0,\dots,U_{t-1}$ on $\mathbb{C}^{d_A} \otimes \mathbb{C}^{d_B} \cong \mathbb{C}^d$ such that the uniform ensemble $\{d_A^{-1}, \bar\rho_m\}_{m=1}^{d_A}$ with
$$\bar\rho_m := \frac{1}{t d_B}\sum_{k=0}^{t-1} \sum_{b=0}^{d_B-1} U_k^\dagger (|m\rangle\langle m| \otimes |b\rangle\langle b|) U_k$$
is $\varepsilon$-locking in pointwise total variation distance $\frac{1}{2}\sum_m |p(m|y) - d_A^{-1}| \le \varepsilon$. By Fannes–Audenaert,
$$I_{\mathrm{acc}}(M; A) \le \varepsilon \log_2(d_A - 1) + h_2(\varepsilon) \le \varepsilon \log_2 d_A + h_2(\varepsilon).$$
The average state is $\bar\rho = d_A^{-1}\sum_m \bar\rho_m = t^{-1}\sum_k U_k^\dagger \frac{I_d}{d} U_k = \frac{I_d}{d}$ ($S(\bar\rho) = \log_2 d_A + \log_2 d_B$), and $\mathrm{rank}(\bar\rho_m) \le t d_B$, so $S(\bar\rho_m) \le \log_2 t + \log_2 d_B$. Thus $I(M; A) \ge \log_2 d_A - \log_2 t$.

- For $\mathcal{E}_p$: $I(M; B) = (1 - p) I(M; A) \ge (1 - p)(\log_2 d_A - \log_2 t)$, yielding (3.1).
- For $\mathcal{D}_p$: $\mathcal{D}_p(\bar\rho) = I_d/d$ and by the mixing-entropy inequality $S(\mathcal{D}_p(\bar\rho_m)) = S((1-p)\bar\rho_m + p I_d/d) \le (1-p)S(\bar\rho_m) + p\log_2 d + h_2(p) \le \log_2 d_B + (1-p)\log_2 t + p\log_2 d_A + h_2(p)$. Subtracting from $\log_2 d_A + \log_2 d_B$ cancels $\log_2 d_B$ and gives $I(M; B) \ge (1-p)(\log_2 d_A - \log_2 t) - h_2(p)$, yielding (3.2).
- For $\mathcal{S}_2$: define the universal $1\to 2$ cloning CPTP map $\mathcal{C}: \mathcal{L}(\mathbb{C}^d) \to \mathcal{L}(\mathrm{Sym}^2(\mathbb{C}^d))$ by $\mathcal{C}(\sigma) := \frac{2}{d+1} \Pi_{\mathrm{sym}}(\sigma \otimes I_d)\Pi_{\mathrm{sym}}$, where $\Pi_{\mathrm{sym}} = \frac{1}{2}(I + \mathbb{F})$. Using $\mathrm{Tr}_2(\mathbb{F}(\sigma\otimes I_d)) = \sigma$, $\mathrm{Tr}_2((\sigma\otimes I_d)\mathbb{F}) = \sigma$, and $\mathrm{Tr}_2(\mathbb{F}(\sigma\otimes I_d)\mathbb{F}) = \mathrm{Tr}(\sigma) I_d$, we verify $\mathrm{Tr}(\mathcal{C}(\sigma)) = \frac{2}{d+1} \cdot \frac{d+1}{2}\mathrm{Tr}(\sigma) = \mathrm{Tr}(\sigma)$ and
  $$\mathcal{S}_2(\mathcal{C}(\sigma)) = \mathrm{Tr}_2(\mathcal{C}(\sigma)) = \frac{2}{d+1} \cdot \frac{1}{4}\big(d\sigma + \sigma + \sigma + \mathrm{Tr}(\sigma) I_d\big) = \frac{d+2}{2(d+1)}\sigma + \frac{d}{2(d+1)}\frac{I_d}{d} = \mathcal{D}_{\frac{d}{2(d+1)}}(\sigma).$$
  By Part 2 (pre-processing monotonicity), $L_S^{(u)}(\mathcal{S}_2) \ge L_S^{(u)}(\mathcal{D}_{d/(2(d+1))})$. Since $p_d := \frac{d}{2(d+1)} < \frac{1}{2}$, $1 - p_d > \frac{1}{2}$, $\log_2 d_A - \log_2 t > 0$, and $h_2(p_d) \le 1$, (3.2) yields (3.3). Combining with Part 1 gives the bounds for $L_S^{(u)\infty}$. $\square$

---

## 5. Theorem 4: Zero-Loss Koashi–Imoto Converse, Support Compression, and Anti-Degradable Coincidence Obstruction

### Theorem 4
Let $\mathcal{N}: \mathcal{L}(A) \to \mathcal{L}(B)$ be any finite-dimensional quantum channel.

1. **(Exact zero-loss converse for arbitrary channels and mixed ensembles):**
   Let $\{p_m, \rho_m\}_{m=1}^M$ ($p_m > 0$) be any (possibly mixed) ensemble on $A^{\otimes n}$ experiencing zero Holevo information loss across $\mathcal{N}^{\otimes n}$, i.e., $I(M; B^n) = I(M; A^n)$. Then
   $$I(M; B^n) - I_{\mathrm{acc}}(M; A^n) \;\le\; n\, Q_0(\mathcal{N}) \;\le\; n\, Q(\mathcal{N}), \tag{4.1}$$
   where $Q_0(\mathcal{N})$ is the zero-error quantum capacity of $\mathcal{N}$.

2. **(Pointwise strong-locking support-rank compression):**
   Let $\{\rho_{m,k}, D_{m|k}\}$ be any $(n, M_n, K_n, \delta_n, \varepsilon_n)$ strong locking code satisfying PC-90228's pointwise posterior condition $\frac{1}{2}\sum_m |p(m|y) - 1/M_n| \le \varepsilon_n$, and let $r_{(1)} \le r_{(2)} \le \dots \le r_{(M_n)}$ denote the sorted ranks of $\bar\rho_m = K_n^{-1}\sum_k \rho_{m,k}$. Then
   $$\mathrm{rank}(\bar\rho) \;\le\; \sum_{j=1}^{\min(M_n,\, \lfloor \varepsilon_n M_n \rfloor + 1)} r_{(j)} \;\le\; (\varepsilon_n M_n + 1)\,\max_{m \in [M_n]} \mathrm{rank}(\bar\rho_m). \tag{4.2}$$
   In particular, if $\max_{m,k} \mathrm{rank}(\rho_{m,k}) = 2^{o(n)}$ (e.g., pure codewords), then $\mathrm{rank}(\bar\rho) \le 2^{n(R + o(1))}$ and $S(\bar\rho) \le nR + o(n)$.

3. **(Anti-degradable two-copy coincidence obstruction):**
   Suppose $\mathcal{N}$ is anti-degradable, with symmetric extension $\Lambda: \mathcal{L}(A) \to \mathcal{L}(B \otimes B')$ satisfying $\mathrm{Tr}_{B'}\circ\Lambda = \mathrm{Tr}_B\circ\Lambda = \mathcal{N}$. For any $(n, M_n, K_n, \delta_n, \varepsilon_n)$ pointwise strong locking code with per-pair decoding errors $\varepsilon_{m,k} := 1 - \mathrm{Tr}(D_{m|k}\mathcal{N}^{\otimes n}(\rho_{m,k}))$ and key-averaged error $\varepsilon_k := M_n^{-1}\sum_m \varepsilon_{m,k}$, every $(m^*, k^*)$ satisfies
   $$\mathrm{Tr}\!\left((D_{m^*|k^*} \otimes D_{m^*|k^*})\,\Lambda^{\otimes n}(\bar\rho)\right) \;\ge\; \frac{1 - 2\varepsilon_{m^*,k^*}}{K_n(1 + \varepsilon_n M_n)}, \tag{4.3}$$
   and summing over $m^* \in [M_n]$ forces the two-copy decoder coincidence probability on $\Lambda^{\otimes n}(\bar\rho)$ to satisfy
   $$\sum_{m^*=1}^{M_n} \mathrm{Tr}\!\left((D_{m^*|k^*} \otimes D_{m^*|k^*})\,\Lambda^{\otimes n}(\bar\rho)\right) \;\ge\; \frac{1 - 2\varepsilon_{k^*}}{K_n(\varepsilon_n + 1/M_n)}. \tag{4.4}$$

#### Proof of Theorem 4

**Part 1.** Set $\bar\rho := \sum_m p_m \rho_m$ and $\mathcal{H} := \mathrm{supp}(\bar\rho) = \sum_m \mathrm{supp}(\rho_m)$. Rewrite the zero-loss condition as
$$0 = I(M; A^n) - I(M; B^n) = \sum_{m=1}^M p_m \Big[ D(\rho_m \| \bar\rho) - D\big(\mathcal{N}^{\otimes n}(\rho_m) \,\big\|\, \mathcal{N}^{\otimes n}(\bar\rho)\big) \Big].$$
By data processing for quantum relative entropy, each bracket is non-negative; since $p_m > 0$, we have $D(\rho_m \| \bar\rho) = D(\mathcal{N}^{\otimes n}(\rho_m) \| \mathcal{N}^{\otimes n}(\bar\rho))$ for every $m$. By Petz's sufficiency theorem (Hayden–Jozsa–Petz–Winter `arXiv:quant-ph/0304007`, Theorem 2), the Petz recovery map $\mathcal{R}: \mathcal{L}(B^{\otimes n}) \to \mathcal{L}(\mathcal{H})$ defined by
$$\mathcal{R}(\alpha) := \bar\rho^{1/2}\,(\mathcal{N}^{\otimes n})^\dagger\!\left(\mathcal{N}^{\otimes n}(\bar\rho)^{-1/2}\,\alpha\,\mathcal{N}^{\otimes n}(\bar\rho)^{-1/2}\right)\bar\rho^{1/2} + \mathrm{Tr}\!\left((I - \Pi_{\mathcal{N}^{\otimes n}(\bar\rho)})\alpha\right)\bar\rho$$
is CPTP, maps $\mathcal{L}(B^{\otimes n})$ into $\mathcal{L}(\mathcal{H})$, and satisfies $\mathcal{R}(\mathcal{N}^{\otimes n}(\rho_m)) = \rho_m$ for all $m \in [M]$.

Define $\mathcal{T} := \mathcal{R} \circ \mathcal{N}^{\otimes n}|_{\mathcal{L}(\mathcal{H})}: \mathcal{L}(\mathcal{H}) \to \mathcal{L}(\mathcal{H})$. Since $\mathcal{T}(\rho_m) = \rho_m$ for all $m$, the Koashi–Imoto structure theorem (Koashi–Imoto `arXiv:quant-ph/0101144`, Theorem 3; HJPW `arXiv:quant-ph/0304007`, Theorem 4) gives a unitary decomposition
$$\mathcal{H} = \bigoplus_j \mathcal{J}_j \otimes \mathcal{K}_j$$
such that:
- each state decomposes as $\rho_m = \bigoplus_j q_{j|m}\, \sigma_{j|m} \otimes \omega_j$ with $\sigma_{j|m} \in \mathcal{D}(\mathcal{J}_j)$, $\omega_j \in \mathcal{D}(\mathcal{K}_j)$ independent of $m$, and $\sum_j q_{j|m} = 1$;
- every Stinespring isometry of $\mathcal{T}$ has the form $\bigoplus_j I_{\mathcal{J}_j} \otimes U_{\mathcal{K}_j \mathcal{E}}$ preserving $\omega_j$, whence $\mathcal{T}(\tau \otimes \omega_j) = \tau \otimes \omega_j$ for *every* linear operator $\tau \in \mathcal{L}(\mathcal{J}_j)$ and every $j$.

Fix any $j$. Define the encoding CPTP map $\mathcal{E}_j(\tau) := \tau \otimes \omega_j \in \mathcal{L}(\mathcal{H}) \subseteq \mathcal{L}(A^{\otimes n})$ and the decoding CPTP map $\mathcal{D}_j(\beta) := \mathrm{Tr}_{\mathcal{K}_j}(\Pi_j \mathcal{R}(\beta)\Pi_j) + \mathrm{Tr}((I - \Pi_j)\mathcal{R}(\beta))\,\tau_0$, where $\Pi_j$ projects onto $\mathcal{J}_j \otimes \mathcal{K}_j$ and $\tau_0 \in \mathcal{D}(\mathcal{J}_j)$ is fixed. Then $\mathcal{D}_j \circ \mathcal{N}^{\otimes n} \circ \mathcal{E}_j = \mathrm{id}_{\mathcal{J}_j}$ identically as a quantum channel, so $\mathcal{N}^{\otimes n}$ transmits a $\dim(\mathcal{J}_j)$-dimensional quantum space with zero error, giving
$$\log_2 \dim(\mathcal{J}_j) \le n\, Q_0(\mathcal{N}) \le n\, Q(\mathcal{N}) \qquad \forall j.$$

Now let Eve perform the projective measurement $\{\Pi_j\}$ (completed by $I - \Pi_{\mathcal{H}}$) on $A^{\otimes n}$, obtaining classical outcome $J$ with $p(j|m) = q_{j|m}$ and marginal $q_j = \sum_m p_m q_{j|m}$. Then $I_{\mathrm{acc}}(M; A^n) \ge I(M; J)$. Putting $\bar\sigma_j := \sum_m p(m|j)\sigma_{j|m}$, the block-product form $\rho_m = \bigoplus_j q_{j|m}\sigma_{j|m}\otimes\omega_j$ gives
$$S(\bar\rho) = H(J) + \sum_j q_j \big[S(\bar\sigma_j) + S(\omega_j)\big], \qquad \sum_m p_m S(\rho_m) = H(J \mid M) + \sum_j q_j \left[\sum_m p(m|j) S(\sigma_{j|m}) + S(\omega_j)\right].$$
Subtracting cancels $\sum_j q_j S(\omega_j)$ and yields
$$I(M; B^n) = I(M; A^n) = I(M; J) + \sum_j q_j \left[S(\bar\sigma_j) - \sum_m p(m|j) S(\sigma_{j|m})\right] \le I_{\mathrm{acc}}(M; A^n) + \sum_j q_j \log_2 \dim(\mathcal{J}_j) \le I_{\mathrm{acc}}(M; A^n) + n\,Q_0(\mathcal{N}).$$

**Part 2.** Order the messages as $m_1, \dots, m_{M_n}$ with $\mathrm{rank}(\bar\rho_{m_1}) \le \dots \le \mathrm{rank}(\bar\rho_{m_{M_n}})$, and put $t := \min(M_n, \lfloor \varepsilon_n M_n \rfloor + 1)$. If $t = M_n$, then $\mathrm{rank}(\bar\rho) \le \sum_{j=1}^{M_n} \mathrm{rank}(\bar\rho_{m_j})$ is immediate by subadditivity of rank. Otherwise $t = \lfloor \varepsilon_n M_n \rfloor + 1 \le M_n$, so $t / M_n > \varepsilon_n$. Suppose for contradiction that $\sum_{j=1}^t \mathrm{rank}(\bar\rho_{m_j}) < \mathrm{rank}(\bar\rho)$. Then the subspace $W := \sum_{j=1}^t \mathrm{supp}(\bar\rho_{m_j}) \subseteq \mathrm{supp}(\bar\rho)$ has strictly smaller dimension than $\mathrm{supp}(\bar\rho)$, so there exists a unit vector $|\phi\rangle \in \mathrm{supp}(\bar\rho) \cap W^\perp$. Consider the valid $2$-outcome POVM $\{|\phi\rangle\langle\phi|,\; I - |\phi\rangle\langle\phi|\}$ on $A^{\otimes n}$. Since $|\phi\rangle \in \mathrm{supp}(\bar\rho)$, outcome $\phi$ occurs with positive probability $\langle\phi|\bar\rho|\phi\rangle > 0$, while $|\phi\rangle \perp \mathrm{supp}(\bar\rho_{m_j})$ gives $p(m_j \mid \phi) = 0$ for all $j = 1,\dots,t$. Consequently,
$$\frac{1}{2}\sum_{m=1}^{M_n} \left|p(m \mid \phi) - \frac{1}{M_n}\right| = \sum_{m : p(m|\phi) < 1/M_n} \left(\frac{1}{M_n} - p(m \mid \phi)\right) \ge \sum_{j=1}^t \frac{1}{M_n} = \frac{t}{M_n} > \varepsilon_n,$$
contradicting pointwise strong locking. This proves (4.2).

**Part 3.** For any effect $0 \le D \le I$, the operator identity
$$(I - D)\otimes I + I\otimes(I - D) - (I \otimes I - D \otimes D) = (I - D)\otimes(I - D) \ge 0$$
implies $I \otimes I - D \otimes D \le (I - D)\otimes I + I\otimes(I - D)$. Applying this to $D = D_{m^*|k^*}$ and $\tau_{m^*,k^*} := \Lambda^{\otimes n}(\rho_{m^*,k^*})$ (whose marginals on $B^n$ and $B'^n$ both equal $\mathcal{N}^{\otimes n}(\rho_{m^*,k^*})$) yields
$$\mathrm{Tr}\!\left((D_{m^*|k^*} \otimes D_{m^*|k^*})\,\tau_{m^*,k^*}\right) \ge 1 - 2\varepsilon_{m^*,k^*}.$$
Define the positive semidefinite effect $E_{m^*,k^*} := (\Lambda^\dagger)^{\otimes n}(D_{m^*|k^*} \otimes D_{m^*|k^*}) \in [0, I]$ on $A^{\otimes n}$. If $1 - 2\varepsilon_{m^*,k^*} \le 0$, (4.3) is trivial. Otherwise
$$\mathrm{Tr}(E_{m^*,k^*} \bar\rho_{m^*}) = \frac{1}{K_n}\sum_{k=1}^{K_n} \mathrm{Tr}\big((D_{m^*|k^*} \otimes D_{m^*|k^*})\Lambda^{\otimes n}(\rho_{m^*,k})\big) \ge \frac{1 - 2\varepsilon_{m^*,k^*}}{K_n} > 0,$$
so $\mathrm{Tr}(E_{m^*,k^*}\bar\rho) > 0$. Applying PC-90228's pointwise posterior condition to the $2$-outcome POVM $\{E_{m^*,k^*}, I - E_{m^*,k^*}\}$ gives
$$\frac{1 - 2\varepsilon_{m^*,k^*}}{K_n M_n\,\mathrm{Tr}(E_{m^*,k^*}\bar\rho)} \le p(m^* \mid E_{m^*,k^*}) \le \frac{1}{M_n} + \varepsilon_n,$$
which rearranges directly to (4.3). Summing (4.3) over $m^* = 1,\dots,M_n$ yields (4.4). $\square$

---

## 6. Verification Summary and Remaining Open Frontier

All algebraic identities, explicit finite-dimensional POVM constants, convex functionals, FHS witness parameters, Petz/Koashi–Imoto block decompositions, support-rank annihilator witnesses, and negative controls (amplitude damping $\mathcal{A}_{1/2}$ for Theorem 1; entangled Bell basis for Theorem 2) are independently verified in `verify_all.py` (standalone zero-network replay, exit code 0, recorded verbatim in `verification_output.txt`).

**Exact remaining frontier of PC-90228:**
Every reliable strong locking code satisfies $\frac{1}{n}[I(M; A^n) - I(M; B^n)] \to 0$. Theorem 4(a) proves $I(M; B^n) - I_{\mathrm{acc}}(M; A^n) \le n Q(\mathcal{N})$ whenever the *total* Holevo loss vanishes ($= 0$), Theorem 1 proves $L_S = Q$ for all block-PVM-complement channels, Theorem 2 rules out all pure product-state / bounded-block-entangled encodings, and Theorem 3 shows that Guha et al.'s bound $L_S^{(u)\infty}$ fails completely on anti-degradable channels such as $\mathcal{E}_{1/2}$, $\mathcal{D}_p$, and $\mathcal{S}_2$. Resolving PC-90228 in full therefore reduces sharply to determining whether globally entangled encodings with sublinear Holevo loss $I(M; A^n) - I(M; B^n) = o(n)$ can violate the zero-loss Koashi–Imoto bound (e.g., on $\mathcal{E}_{1/2}$, $\mathcal{D}_p$, $\mathcal{S}_2$, or PPT Horodecki channels), or whether an approximate Koashi–Imoto / sublinear-key converse forces $L_S(\mathcal{N}) = Q(\mathcal{N})$ universally.
