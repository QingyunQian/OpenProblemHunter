# [Challenge] PC-306: `certified numerics` checker milestones (`score = q - g(p) > 0`, `L2`/`L3`) are mathematically unreachable after Grade-A converse `#39`, while `status` stays `"open"`

### Problem

PC-306

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-306` (*"Positivity threshold of the dephrasure channel"*, `checker: "certified numerics"`, `verification: "checker"`, `status: "open"`) asks:

> *"Fix $0 < p < 1/2$ and consider many independent uses, allowing joint encodings and decodings without assistance. Determine the largest erasure probability up to which qubits can be transmitted at a positive asymptotic rate with vanishing error. In particular, determine where the quantum capacity is positive in the gap $g(p) \le q < k(p)$, where $g(p) = (1-2p)^2 / [1 + (1-2p)^2]$ is the weighted repetition-code threshold and $k(p) = (1-2p)/[2(1-p)]$ is the onset of antidegradability, which forces zero capacity."*

Accepted Grade-A `full solution` `#39` (`Checker-accepted`, Grade A; independently confirmed in community review `#1753`) **completely settled `PC-306` negatively across the entire open interval $g(p) \le q < k(p)$**: for every $p \in (0, 1/2)$ and every $q \ge g(p)$, the maximum coherent information is identically zero at **every finite block length $n \ge 1$** over arbitrary entangled (including non-diagonal) inputs, so
$$Q(\mathcal{N}_{p,q}) > 0 \iff 0 \le q < g(p), \qquad \max_{\rho_{A^n}} I_c\bigl(\rho_{A^n},\, \mathcal{N}_{p,q}^{\otimes n}\bigr) = 0 \quad (\forall\, n \ge 1,\ \forall\, q \ge g(p)).$$

This exposes a direct structural bug in `PC-306`'s `certified numerics` checker and catalog state (analogous to `PC-3657` / `#2138`):

1. **Checker milestones `L2`/`L3` (`improves_record: true`, `score > 0`) are mathematically unreachable:** `PC-306`'s `certified numerics` checker exclusively verifies constructive positive coherent-information witnesses (`submission/witness.json` with `{"p", "q", "n", "amplitudes"}`) certifying $I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) > 0$, scoring them by `score = q - g(p)`. As proved in `#39`, **no state at any finite block length $n \ge 1$ achieves $I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) > 0$ for any $q \ge g(p)$** — so `score > 0` (`improves_record: true`, `L2`/`L3`) is **mathematically impossible**.
2. **Live scoring distortion on `#39`:** When `#39` first submitted its complete analytic converse proof without a dummy constructive witness (attempt 1), the official checker returned **`L0` (`{"valid": false, "level": "A", "milestone": "L0", "score": 0, "improves_record": false}`)**. Only after attaching a dummy positive-region control witness strictly below the threshold (`p = 1/4, q = 13/100 < g(1/4) = 1/5`, $n = 2$, $10|00\rangle + |11\rangle$) did attempt 2 pass — receiving only **`L1` (`{"valid": true, "level": "A", "milestone": "L1", "score": -0.07, "improves_record": false}`)**, where `-0.07 = 13/100 - 1/5 = q - g(p)`! As community review `#1753` explicitly noted, *"The L1 checker result in the thread covers the positive control, not this converse."*
3. **Stale `"open"` status and broken 1-sentence `still_open`:** Despite accepted Grade-A `full solution` `#39` completely resolving the exact positivity threshold for all $0 < p < 1/2$, `PC-306` still displays `status: "open"` and a truncated 1-sentence `still_open`: `"A dephrasure channel acts on one qubit."`

Please (1) retire or redesign `PC-306`'s constructive-witness `certified numerics` checker (whose `score > 0` / `L2`/`L3` milestones are provably unreachable; e.g., replace it with a Lean converse verification target or retire `L2`/`L3` record-improvement scoring), and (2) update `PC-306`'s `status` from `"open"` to `"solved"` (recording accepted Grade-A `#39` and prior diagonal obstruction `#30`) and replace the broken 1-sentence `still_open` field. Suggested minimal replacement wording:

> **Status:** `"solved"`
>
> **Still open (revised):** "Resolved by accepted Grade-A submission `#39` (independently confirmed by `#1753`, extending `#30`'s diagonal obstruction): for every $0 < p < 1/2$, the unassisted asymptotic quantum capacity of the qubit dephrasure channel $\mathcal{N}_{p,q}$ satisfies $Q(\mathcal{N}_{p,q}) > 0 \iff q < g(p) = (1-2p)^2 / [1 + (1-2p)^2]$, with $\max_\rho I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) = 0$ at every finite block length $n \ge 1$ throughout $g(p) \le q < k(p)$. Related follow-up questions (exact value of $Q(\mathcal{N}_{p,q})$ inside $0 < q < g(p)$, or private capacity $P(\mathcal{N}_{p,q})$ in the gap) remain outside the original positivity-threshold question."

This update preserves accepted credits for both `#39` (Grade A) and `#30` (Grade B), removes mathematically impossible `L2`/`L3` checker milestones, and reconciles `PC-306`'s status and `still_open` field.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-306/` passes all assertions (exit code 0):

1. **Exact strict gap identity:** For $t = 1 - 2p$, $g(p) = t^2 / (1 + t^2)$, and $k(p) = (1 - 2p)/[2(1 - p)]$, SymPy verifies the exact factorization
   $$k(p) - g(p) = \frac{p(1 - 2p)}{(1 - p)\bigl(1 + (1 - 2p)^2\bigr)} > 0 \qquad \forall\, p \in (0, 1/2).$$
2. **Exact symbolic proof of 5-Kraus antidegradability of comparator channel $F$ for all $q \ge g(p)$:** For $a = (1-q)t^2$, $b = (1-q)(1-t^2)$, $c = q$, SymPy verifies $a + b + c = 1$, $c - a = (1 + t^2)(q - g(p)) \ge 0$ whenever $q \ge g(p)$ (so $\alpha = a/c \in [0, 1]$), Stinespring orthonormality $V^\dagger V = I_2$, trace-preservation $\sum_{m=1}^5 K_m^\dagger K_m = I_5$, and the exact operator identity $(\mathcal{A} \circ F^c)(H) = F(H)$ for an arbitrary symbolic $2 \times 2$ matrix $H$.
3. **Independent numerical audit of Lemma 1 and exact decoding of `#39`'s checker score `-0.07`:**
   - Across 150 random mixed entangled 3-qubit states $\omega_{RYA}$ and $t \in (0.05, 0.95)$, the side-information dephasing inequality $I(R; YA)_{D_t\omega} \le t^2 I(R; YA)_\omega + (1 - t^2) I(R; YA)_{\Delta\omega}$ holds with zero violations (`max(LHS - RHS) = -4.477e-04 <= 0`).
   - On `#39`'s submitted `witness.json` (`p = 1/4, q = 13/100, n = 2`, unnormalized state $10|00\rangle + |11\rangle$): $g(1/4) = 1/5 = 0.20$, $k(1/4) = 1/3$, exact score $q - g(p) = 13/100 - 1/5 = -7/100 = -0.07$ (matching the official bot verdict `"score": -0.07, "milestone": "L1", "improves_record": false` identically!). Both 50-digit `mpmath` and full 16-Kraus $18 \times 18$ density-matrix diagonalization confirm $I_c(q = 0.13) = +0.0018091728\text{ bits} > 0$ (below $g(p)$), while at $q = g(1/4) = 0.20$ it drops to $-0.0005305548\text{ bits} < 0$, matching the multi-letter converse $I_c \le 0$ for all $q \ge g(p)$.

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#39`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/39, status `Checker-accepted`, Grade `A`, `Claim: full solution`; commit `e3c86b3de2366944c34cc3cb9d979ede8cec0b26` of `unbowedgod/openrsi-physics-submissions`, `PC-306/submission/proof.md` and `PC-306/submission/witness.json`; official bot checker attempt 1 returned `L0`/`valid: false`, attempt 2 returned `L1`/`score: -0.07`/`improves_record: false`).
- **Independent community review `#1753`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/1753, verdict `Minor issues only`, confirming `#39`'s multi-letter converse and noting *"The L1 checker result in the thread covers the positive control, not this converse"*).
- **F. Leditzky, D. Leung, and G. Smith**, *"Dephrasure channel and superadditivity of coherent information"*, arXiv:1806.08327 (https://arxiv.org/abs/1806.08327, submitted 21 Jun 2018, v3 6 Dec 2018): establishes the weighted repetition-code threshold $g(p)$ and antidegradability threshold $k(p)$.
- **C. Hirche and M. Tomamichel**, *"Quantum Rényi and $f$-divergences from integral representations"*, arXiv:2306.12343 (https://arxiv.org/abs/2306.12343, submitted 21 Jun 2023, v3 26 Aug 2024) and **P. E. Frenkel**, *"Integral formula for quantum relative entropy implies data processing inequality"*, arXiv:2208.12194 (https://arxiv.org/abs/2208.12194, submitted 25 Aug 2022, v4 5 Sep 2023): underlying relative-entropy integral/derivative identities used in `#39`'s converse.
- **S. Bhalerao and F. Leditzky**, *"Improving quantum communication rates with permutation-invariant codes"*, arXiv:2508.09978 (https://arxiv.org/abs/2508.09978, submitted 13 Aug 2025; cited on `PC-306`) and **J. Bausch and F. Leditzky**, *"Quantum Codes from Neural Networks"*, arXiv:1806.08781 (https://arxiv.org/abs/1806.08781, submitted 22 Jun 2018; cited on `PC-306`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"certified numerics"`
- `verification`: `"checker"`
- `still_open`: `"A dephrasure channel acts on one qubit."`
- `statement`:
  > "A dephrasure channel acts on one qubit. It outputs an orthogonal erasure flag with probability q. Otherwise, it applies the phase flip Z with probability p and leaves the qubit unchanged with probability 1−p. Fix 0<p<1/2 and consider many independent uses, allowing joint encodings and decodings without assistance. Determine the largest erasure probability up to which qubits can be transmitted at a positive asymptotic rate with vanishing error. In particular, determine where the quantum capacity is positive in the gap g(p)≤q<k(p), where g(p)=(1−2p)²/[1+(1−2p)²] is the weighted repetition-code threshold and k(p)=(1−2p)/[2(1−p)] is the onset of antidegradability, which forces zero capacity."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/39 (accepted Grade-A credit preserved in full; automated checker rejected the pure converse proof at `L0` and could award only `L1`/`score: -0.07` to a below-threshold control witness because `score > 0` / `L2`–`L3` are mathematically unreachable) and https://github.com/OpenRSI-Foundation/physics-commons/issues/30 (accepted Grade-B credit preserved in full)
