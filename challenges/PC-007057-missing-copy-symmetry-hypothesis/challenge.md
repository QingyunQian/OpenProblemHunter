# [Challenge] PC-7057: Missing copy-symmetry hypothesis falsifies the stated Myrvold premise at |<ψ|φ>| ≤ 1/√2 and makes still_open already refuted by accepted #256

### Problem

PC-7057

### Challenge type

Statement is ambiguous or differs from its source

### Description

`PC-7057` (*Ontological distinctness of high-overlap pure states under preparation uninformativeness*) suffers from a missing copy-symmetry (exchangeability) hypothesis that creates two simultaneous defects across `statement` and `still_open`:

1. **False background premise / departure from Myrvold (`arXiv:1803.04023`, Secs. V–VI) in `statement`:**
   The `statement` imposes only the Born rule for joint measurements on independently prepared copies, pairwise PUC, and Myrvold's Principle of Extendibility, and asserts: *"Myrvold proves ontological distinctness for singles when $|\langle\psi|\phi\rangle| \le 1/\sqrt{2}$. Under the same assumptions, does the conclusion also hold for $1/\sqrt{2} < |\langle\psi|\phi\rangle| < 1$? A proof must show that the two preparations can be distinguished with probability one from the ontic description of a whole containing the single system, in the sense of Myrvold's Section V."*

   Without an additional copy-symmetry hypothesis equating the single-copy overlaps across identical copies, **even Myrvold's $|\langle\psi|\phi\rangle| \le 1/\sqrt{2}$ conclusion is false for a designated single system.** For **any** two distinct pure states $|\psi\rangle, |\phi\rangle \in \mathbb{C}^d$ with $0 < |\langle\psi|\phi\rangle| = c < 1$ (including $|\langle 0|+\rangle| = 1/\sqrt{2}$ and $c = 1/2$), set $\alpha := 1 - \sqrt{1 - c^2} \in (0, 1)$, $\Lambda_1 := \{0, 1, \star\}$, and
   $$P_0^{(1)} := (1 - \alpha)\delta_0 + \alpha\delta_\star, \qquad P_1^{(1)} := (1 - \alpha)\delta_1 + \alpha\delta_\star.$$
   For every $n \ge 1$ (and simultaneously on the single countably infinite containing whole $\Omega_\infty := \Lambda_1 \times \{0, 1\}^{\mathbb{N}_{\ge 2}}$), define the product model $\Omega_n := \Lambda_1 \times \{0, 1\}^{n-1}$ with preparation measures $P_s := P_{s_1}^{(1)} \otimes \delta_{(s_2, \dots, s_n)}$. Given any finite-outcome joint POVM $E = \{E_j\}$ on $(\mathbb{C}^d)^{\otimes n}$ and tail $(t_2, \dots, t_n) \in \{0, 1\}^{n-1}$, contracting copies $2, \dots, n$ onto $|\psi_{t_2}\rangle \otimes \cdots \otimes |\psi_{t_n}\rangle$ produces a valid single-copy POVM $M^{(t_2,\dots,t_n)}$ on copy 1 whose outcome distributions satisfy $\sum_j \min(a_j, b_j) = 1 - \frac{1}{2}\|a - b\|_1 \ge 1 - \sqrt{1 - c^2} = \alpha$, yielding exact nonnegative response probabilities $r_j(\star) = \min(a_j, b_j)/C$, $r_j(0) = (a_j - \alpha r_j(\star))/(1-\alpha)$, $r_j(1) = (b_j - \alpha r_j(\star))/(1-\alpha)$. This model:
   - reproduces the Born rule identically for **every** finite-outcome joint POVM on $(\mathbb{C}^d)^{\otimes n}$ (including all $k$-copy PBR antidistinguishing measurements);
   - satisfies exact pairwise PUC (in fact full $n$-way PBR preparation independence) for every independent prior;
   - satisfies Myrvold's Principle of Extendibility for every $n \ge 1$ inside one containing whole $\Omega_\infty$;
   - yet keeps **strictly positive ontic overlap $\alpha = 1 - \sqrt{1 - c^2} > 0$ on the designated copy 1**, bounding every measurable copy-1 decoder's error below by $\alpha / 2 > 0$ independently of $n$ (e.g., at $|\langle 0|+\rangle| = 1/\sqrt{2}$, $\alpha = 1 - 1/\sqrt{2} \approx 0.292893$, error $\ge 0.146447$ for all $n$), while the uniform-random-copy success is $1 - \alpha/(2n) \to 1$.

   Indeed, Myrvold (`arXiv:1803.04023`, Sec. V, p. 6; Sec. VI, Eq. (47)) proves only that at most one of $N$ copies is undetermined, yielding **randomly chosen copy** guessing probability $\ge 1 - 1/(2N)$, and implicitly relies on symmetry among identical copies to pass from a random copy to an arbitrary designated single system.

2. **`still_open` is already answered negatively by accepted `#256` (Proposition 2):**
   In the current catalog snapshot, `still_open` explicitly states: *"Under only Born probabilities, pairwise PUC, and Myrvold's Extendibility (without extra copy symmetry), prove that pure states with $1/\sqrt{2} < |\langle\psi|\phi\rangle| < 1$ are distinguishable with probability one for a designated single system from the ontic state of a containing whole (Myrvold's Sec. V), or give a counterexample with nonzero ontic overlap."*

   That exact "or give a counterexample with nonzero ontic overlap" alternative (without copy symmetry) is **already proved and accepted** in `#256` (`Machine-verified`, Grade B, `proof.md` Section 4.2, Proposition 2, commit `68233a16b02a`), which exhibits this exact $\Lambda_1 \times \{0, 1\}^{\mathbb{N}_{\ge 2}}$ product model. Meanwhile, the **uniformly-chosen-copy** version of Myrvold's problem for all $1/\sqrt{2} < |\langle\psi|\phi\rangle| < 1$ is already completely proved in `#256` (Lean-verified L4 theorem `high_overlap_single_copy_decoding`) and quantitatively sharpened to $\Theta(1/(n\sqrt{1-c^2}))$ in accepted `#452` (`AI-checked`, Grade B), and the **copy-symmetric + embedding-invariant** designated-copy Radon–Nikodym decoder is already proved in `#256` Proposition 3.

#### Minimal replacement wording

1. In `statement`, clarify that Myrvold (`arXiv:1803.04023`, Secs. V–VI) proves uniform-random-copy guessing success $\ge 1 - 1/(2N)$ for $|\langle\psi|\phi\rangle| \le 1/\sqrt{2}$ under pairwise PUC and Extendibility, and that transferring this bound to a *designated* single system requires copy symmetry (e.g., equal single-copy ontic overlaps across copies in each containing $N$-copy whole).
2. Reconcile `status` and `still_open` with accepted `#256` and `#452`: record that (a) without copy symmetry, designated-copy distinguishability is **refuted** for all $0 < |\langle\psi|\phi\rangle| < 1$ by the $\Lambda_1 \times \{0, 1\}^{\mathbb{N}_{\ge 2}}$ product counterexample (`#256`, Prop. 2); (b) for a uniformly chosen copy (and for a designated copy under copy symmetry and embedding invariance), the high-overlap question $1/\sqrt{2} < |\langle\psi|\phi\rangle| < 1$ is resolved affirmatively by `#256` (Lean L4 + Prop. 3) and `#452` (tight $\Theta(1/(n\sqrt{1-c^2}))$ rate). If a narrower open question is retained (e.g., whether copy symmetry can be weakened to a weaker physical postulate, or formalizing the continuous-whole Proposition 3 in Lean), state that explicitly in `still_open`.

#### Unaffected scope

Both accepted solutions `#256` (`Machine-verified` L4 `high_overlap_single_copy_decoding`, plus Propositions 2–4) and `#452` (`AI-checked`, tight finite-$n$ error bounds) are mathematically sound and should remain listed with full credit.

### Evidence and references

1. **Primary source (posed):** W. C. Myrvold, *"A $\psi$-ontology result without the Cartesian product assumption"*, *Phys. Rev. A* **97**, 052109 (2018), [arXiv:1803.04023](https://arxiv.org/abs/1803.04023) (Sec. V, p. 6: *"at most one of the systems has its quantum state undetermined by the ontic state $\lambda$ ... If one of these systems is chosen at random, the probability of choosing a system in a definite quantum state is at least $1 - 1/N$"*; Sec. VI, Eq. (47): $P(\text{correct guess}) \ge 1 - 1/(2N)$).
2. **Accepted community solutions on PC-7057:**
   - [#256](https://github.com/OpenRSI-Foundation/physics-commons/issues/256) (`Machine-verified`, Grade B, Lean L4 `high_overlap_single_copy_decoding`, commit `68233a16b02a` of `hamzaab66/physics-commons-pc7057`, `proof.md` Sec. 4.2 Proposition 2 giving the explicit $\Lambda_1 \times \{0, 1\}^{\mathbb{N}_{\ge 2}}$ counterexample without copy symmetry and Sec. 4.3 Proposition 3 giving the conditional probability-one Radon–Nikodym decoder under copy symmetry + embedding invariance).
   - [#452](https://github.com/OpenRSI-Foundation/physics-commons/issues/452) (`AI-checked`, Grade B, proving $\frac{1}{72}\min\{1, 1/(ns)\} \le R_n(c) \le \min\{(1-s)/2, \max(6, 2/s)/n\}$ with $s = \sqrt{1-c^2}$).
3. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json`, entry `PC-007057`.
4. **Standalone reproduction (`verify.py`):** Explicitly constructs $\Omega_n = \{0,1,\star\} \times \{0,1\}^{n-1}$ across both Myrvold's regime ($c = 1/\sqrt{2}$ with exact 4-outcome PBR measurement, $c = 1/2$) and high overlaps ($c = 0.85, 0.90, 0.95$) in $d = 2, 3, 4$, verifying exact Born rule reconstruction ($\le 1.11\times 10^{-16}$), exact pairwise PUC under non-uniform priors ($\le 1.11\times 10^{-16}$), constant copy-1 error $\alpha/2 > 0$ ($\approx 0.146447$ at $c = 1/\sqrt{2}$), and uniform-copy success $1 - \alpha/(2n)$.

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/256 and https://github.com/OpenRSI-Foundation/physics-commons/issues/452 (both preserved in full)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-007057`
- **status:** `partially_resolved`
- **statement:** *"Consider finite-dimensional quantum systems in an ontological model reproducing Born probabilities, including the joint measurements on independently prepared copies. Impose Myrvold's Preparation Uninformativeness Condition (PUC): for each pair of subsystems independently assigned preparation labels \(x,y\), average over the other preparation choices, and require that the conditional law of \((x,y\) given the complete joint ontic state of all copies factors into its two conditional marginals, almost surely. Impose his Principle of Extendibility, so a system of finitely many identical copies can be considered part of a jointly modeled arbitrarily large collection of the same type. Myrvold proves ontological distinctness for singles when \(|\langle\psi|\phi\rangle|\le1/\sqrt2\). Under the same assumptions, does the conclusion also hold for \(1/\sqrt2<|\langle\psi|\phi\rangle|<1\)? A proof must show that the two preparations can be distinguished with probability one from the ontic description of a whole containing the single system, in the sense of Myrvold's Section V. A counterexample would reproduce the stipulated quantum statistics while admitting nonzero ontic overlap in that case."*
- **still_open:** *"Under only Born probabilities, pairwise PUC, and Myrvold's Extendibility (without extra copy symmetry), prove that pure states with 1/√2 < |⟨ψ|φ⟩| < 1 are distinguishable with probability one for a designated single system from the ontic state of a containing whole (Myrvold's Sec. V), or give a counterexample with nonzero ontic overlap."*
