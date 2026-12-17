# [Challenge] PC-2373: Resolved negatively in the (2,2,2,2) scenario by Pompili & Weilenmann arXiv:2610.06604v2 (16 Dec 2026, before the 17 Dec snapshot)

### Problem

PC-2373

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

`PC-2373` (*Can information causality characterize the full two-setting quantum Bell behavior?*) is listed as `partially_resolved`, cites only version 1 of Pompili and Weilenmann (`arXiv:2610.06604v1`) with the `settled` note *"Pompili and Weilenmann (2026) disproved the multi-setting conjecture by building post-quantum bipartite correlation sets in $(n+1, n+1, 2, 2)$ scenarios for every $n \ge 2$ ... leaving $(2,2,2,2)$ open"*, and asks in `still_open`:

> *"In the $(2,2,2,2)$ binary-input, binary-output no-signaling scenario with arbitrary marginals, decide whether obeying generalized information causality for all finite-copy adaptive one-way random-access protocols implies a quantum realization: prove a violation for every post-quantum behavior or exhibit one obeying all protocols."*

This exact $(2,2,2,2)$ open question was **resolved in the negative** by Pompili and Weilenmann in **`arXiv:2610.06604v2`** (posted **16 December 2026**, one day before the 17 December 2026 catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c`):

1. **Explicit $(2,2,2,2)$ post-quantum behavior $P^*$ (`arXiv:2610.06604v2`, Eq. (4) / Eq. (S85)):**
   $$P^*(a,b \mid x,y) = \begin{array}{c|cccc}
   xy \backslash ab & 00 & 01 & 10 & 11 \\ \hline
   00 & 1/16 & 3/16 & 0 & 3/4 \\
   01 & 1/4 & 0 & 1/4 & 1/2 \\
   10 & 1/16 & 3/16 & 0 & 3/4 \\
   11 & 0 & 1/4 & 1/2 & 1/4
   \end{array}$$
   This is a valid normalized no-signaling behavior with non-uniform marginals $p_A(0|x) = 1/4$ ($x \in \{0,1\}$), $p_B(0|0) = 1/16$, $p_B(0|1) = 1/2$, full correlators $(C_{00}, C_{01}, C_{10}, C_{11}) = (5/8, 1/2, 5/8, -1/2)$, Bell-nonlocal CHSH value $9/4 > 2$, and Tsirelson–Landau–Masanes correlator sum $2\arcsin(5/8) + 2\arcsin(1/2) \approx 2.397461 < \pi$.

2. **Outside both commuting-operator quantum correlations $Q_c$ and almost-quantum correlations $\tilde{Q}$ (`arXiv:2610.06604v2`, Lemma C1, Eqs. (S77)–(S84)):**
   In any commuting-operator projective realization $(|\psi\rangle, \{E_x, I-E_x\}, \{F_y, I-F_y\})$, the four zero probabilities $P^*(1,0|0,0) = P^*(0,1|0,1) = P^*(1,0|1,0) = P^*(0,0|1,1) = 0$ enforce $F_0|\psi\rangle = E_0 F_0|\psi\rangle$, $E_0|\psi\rangle = E_0 F_1|\psi\rangle$, $F_0|\psi\rangle = E_1 F_0|\psi\rangle$, and $E_1 F_1|\psi\rangle = 0$. Computing $\langle\psi|F_0 F_1|\psi\rangle$ in two ways gives both $\langle\psi|F_0 E_0 F_1|\psi\rangle = \langle\psi|F_0 E_0|\psi\rangle = P^*(0,0|0,0) = 1/16$ and $\langle\psi|F_0 E_1 F_1|\psi\rangle = 0$, a contradiction (and the same algebraic relation excludes $P^*$ from $\tilde{Q}$).

3. **Obeys generalized information causality for ALL $n$, ALL database distributions, ALL noisy channels, and ALL finite-copy adaptive one-way protocols (`arXiv:2610.06604v2`, Theorem 2, Eq. (17), Eqs. (S87)–(S92)):**
   The conditional channels $W_{xy}(b|a) = P^*(a,b|x,y)/p_A(a|x)$ are binary Z-channels (up to relabeling):
   $$W_{00} = W_{10} = \begin{pmatrix} 1/4 & 0 \\ 3/4 & 1 \end{pmatrix}, \qquad W_{01} = \begin{pmatrix} 1 & 1/3 \\ 0 & 2/3 \end{pmatrix}, \qquad W_{11} = \begin{pmatrix} 0 & 2/3 \\ 1 & 1/3 \end{pmatrix}.$$
   Their exact fixed-input KL contraction coefficients at reference input $p_{A|x} = (1/4, 3/4)^T$ are
   $$\eta_{00} = \eta_{10} = \frac{\log(15/16)}{\log(3/4)} \approx 0.2243397393, \qquad \eta_{01} = \eta_{11} = \frac{\log(1/2)}{\log(1/4)} = \frac{1}{2},$$
   giving $\eta_{x0} + \eta_{x1} \approx 0.7243397393 < 1$ for both $x \in \{0, 1\}$. By Theorem 2 (Eqs. (S33)–(S34)) of `arXiv:2610.06604v2`, $P^*$ (and the entire convex set $\mathrm{conv}(\mathcal{L} \cup \{P^*\})$) satisfies $\sum_{s=0}^{n-1} I(X_s : T_s \mid X_{<s}) \le I(M : M')$ for every database length $n$, every joint database distribution, every classical channel $M \to M'$, and every finite-copy adaptive protocol.

#### Minimal replacement / fix

Update `PC-2373` to:
1. Cite `arXiv:2610.06604v2` (16 December 2026) in `sources` and `settled`, replacing the outdated statement that Pompili & Weilenmann leave $(2,2,2,2)$ open.
2. Mark `PC-2373` as resolved in the literature (negative answer for $(2,2,2,2)$ with arbitrary marginals via $P^*$ in Eq. (4) / Eq. (S85)), and retire or clearly re-scope `still_open` and the Lean checking program (e.g., to open follow-up questions such as whether generalized IC characterizes the symmetric/uniform-marginal slice of $(2,2,2,2)$ quantum behaviors, or formalizing the $P^*$ proof in Lean).

#### Unaffected scope

All earlier literature entries (`arXiv:0906.3464` and `arXiv:2609.10508`) remain accurate for full correlators / partial quantum boundary recovery and should be retained alongside the updated `arXiv:2610.06604v2` resolution. There are no community solutions currently listed on `PC-2373`.

### Evidence and references

1. **Pre-snapshot resolution paper (directly opened):** M. Pompili and M. Weilenmann, *"Information causality does not single out the set of quantum correlations"*, [arXiv:2610.06604v2](https://arxiv.org/abs/2610.06604) (posted 16 Dec 2026; Abstract, Eq. (4) & Eq. (17), Theorem 2 / Eqs. (S33)–(S34), and Supplementary Section C.1 Lemma C1 & Eqs. (S77)–(S92)).
2. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json`, entry `PC-002373` (which links only `https://arxiv.org/html/2610.06604v1`).
3. **Standalone reproduction (`verify.py`):** Exact `fractions.Fraction` verification of normalization, no-signaling, marginals, Fritz Lemma C1 zeros and $h = 1/16$, exact CHSH $= 9/4$ and TLM $= 2.397461 < \pi$, exact conditional channel matrices $W_{xy}$, and independent numerical maximization of $D(W_{xy}q \,\|\, W_{xy}p)/D(q \,\|\, p)$ confirming $\eta_{00} = \eta_{10} = 0.2243397393$, $\eta_{01} = \eta_{11} = 0.5000000000$ to $< 10^{-9}$, hence $\eta_{x0} + \eta_{x1} = 0.7243397393 < 1$.

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-002373`
- **status:** `partially_resolved`
- **still_open:** *"In the (2,2,2,2) binary-input, binary-output no-signaling scenario with arbitrary marginals, decide whether obeying generalized information causality for all finite-copy adaptive one-way random-access protocols implies a quantum realization: prove a violation for every post-quantum behavior or exhibit one obeying all protocols."*
- **settled (excerpt):** *"Pompili and Weilenmann (2026) disproved the multi-setting conjecture by building post-quantum bipartite correlation sets in (n + 1, n + 1, 2, 2) scenarios for every n ≥ 2 (from 3 inputs, 2 outcomes per party) obeying all compatible information-causality protocols, leaving (2,2,2,2) open."* (`https://arxiv.org/abs/2610.06604`)
