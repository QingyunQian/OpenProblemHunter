# [Challenge] PC-238: Registered Lean checker awards maximum `L4` / `level: A` / `score: 1` for formalizing Aaronson & Arkhipov's 2010 Lemma 56, published 16 years before freeze

### Problem

PC-238

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-238` (*"The Permanent-of-Gaussians hardness conjecture for boson sampling"*, `checker: "checker for a scoped milestone"`, `verification: "lean"`, `status: "open"`) asks whether the relative-error Gaussian Permanent Estimation problem `GPE_×` is `#P`-hard under randomized polynomial-time Turing reductions — explicitly noting right in its own `statement` that *"Because permanent anticoncentration is now established for complex Ginibre matrices"* (citing Koehler & Leung, `arXiv:2607.20329`, Jul 2026).

Yet `PC-238`'s registered Lean 4 checking program targets ONLY a single theorem (`ginibre_permanent_fourth_moment`, reproduced verbatim in `#634`'s `submission/Solution.lean`, lines 1877–1879):

```lean
theorem ginibre_permanent_fourth_moment (n : ℕ) (hn : 0 < n) :
    Integrable (normalizedPermanentFourthPower n) (coordinateLaw n) ∧
      (∫ g, normalizedPermanentFourthPower n g ∂(coordinateLaw n)) = (n : ℝ) + 1
```

where `normalizedPermanentFourthPower n g = (‖(ginibreMatrix n g).permanent‖ ^ 2 / (n.factorial : ℝ)) ^ 2`, i.e.,
$$\mathbb{E}_{X \sim \mathcal{G}^{n \times n}}\!\left[\left(\frac{|\operatorname{Per}(X)|^2}{n!}\right)^2\right] = n + 1 \iff \mathbb{E}\bigl[|\operatorname{Per}(X)|^4\bigr] = (n+1)(n!)^2,$$
and awards the **maximum possible automated benchmark verdict** — **`{"valid": true, "level": "A", "milestone": "L4", "score": 1}` (`Machine-verified`)** — for formalizing this identity!

This scoring rubric is manifestly unreasonable for three independent reasons:

1. **Verbatim 16-year-old published baseline lemma:** The exact identity $\mathbb{E}[P_n^2] = n + 1$ (with $P_n = |\operatorname{Per}(X)|^2 / n!$) is **verbatim Lemma 56** (`\label{fourthmoment}`, Subsection *Weak Version of the PACC*) of **Aaronson and Arkhipov (`arXiv:1011.3245`, submitted 14 Nov 2010; STOC 2011; *Theory of Computing* 9 (2013), 143–252)** — published **16 years prior** to the 2026 catalog freeze date.
2. **Repeatedly superseded before freeze — even within `PC-238`'s own statement:** Nezami (`arXiv:2104.06423`, Apr 2021) generalized Aaronson–Arkhipov's fourth moment to all $2t$-th permanent moments $\mathbb{E}[|\operatorname{Per}(X)|^{2t}]$ via Schur–Weyl duality, and Koehler & Leung (`arXiv:2607.20329`, Jul 2026 — already listed in `PC-238`'s `sources` and summarized in `PC-238`'s `statement`) proved the full constant-order Permanent Anticoncentration Conjecture (whereas Lemma 56 gives only the $O(1/n)$ Paley–Zygmund lower bound $(1-\varepsilon)^2/(n+1)$).
3. **Live scoring contradiction on `#634`:** Accepted submission `#634` (which transparently declared `Claim: partial result` and explicitly noted *"This formalizes Aaronson and Arkhipov's Lemma 56"*) passed the official automated checker with **`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`** (`accepted 1/1: ['ginibre_permanent_fourth_moment']`), forcing the human/AI review layer (`verification_report[0]["limits"]`: *"Mathematically, `E[|Per(X)|^4] = (n + 1)(n!)^2` is a well-known 2010 lemma (`arXiv:1011.3245`, Section 8.3, Lemma 56)"*) to manually override the automated `level: "A"` / `L4` verdict down to **Grade C** (`Machine-verified/C`). A milestone that requires a manual 2-grade downgrade (`A` $\to$ `C`) whenever solved cleanly should never award `L4` / `level: "A"` / `score: 1`.

Please (a) cap formalization of the published 2010 baseline `ginibre_permanent_fourth_moment` strictly below `L3`/`L4` (e.g., `L1` baseline formalization, `level: "C"`, `improves_record: false`), AND/OR (b) replace the `L4` Lean target with a genuinely open milestone toward `GPE_×` hardness (such as a new worst-to-average-case reduction step or a sharper robustness/noise-tolerance threshold for polynomial interpolation of the permanent), and repair `PC-238`'s truncated `still_open` excerpt. Suggested minimal replacement wording:

> **Checker rubric (revised):** "Formalizing Aaronson & Arkhipov's 2010 fourth-moment identity `ginibre_permanent_fourth_moment` (`arXiv:1011.3245`, Lemma 56) is a published-baseline formalization (`L1`, `improves_record: false`, already completed in `#634`), not an `L4` research breakthrough. Higher milestones (`L3`/`L4`) must establish new reductions or complexity-theoretic progress toward `#P`-hardness of `GPE_×`."
>
> **Still open (revised):** "Determine whether the Gaussian Permanent Estimation problem `GPE_×` (approximating $\operatorname{Per}(X)$ for complex Ginibre matrices $X$ within multiplicative error $\varepsilon$ and failure probability $\delta$ given $\varepsilon^{-1}, \delta^{-1}$ in unary) is `#P`-hard under randomized polynomial-time Turing reductions, i.e., whether $\mathrm{P}^{\#\mathrm{P}} \subseteq \mathrm{BPP}^{\mathcal{O}}$ for every `GPE_×` oracle $\mathcal{O}$."

This adjustment preserves `#634`'s accepted `Machine-verified` Grade-C formalization credit while fixing the broken `L4` / `level: A` automated milestone rubric on `PC-238`.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-238/` passes all assertions (exit code 0):

1. **Exact Gaussian moment match to `PC000238.coordinateLaw`:** For $Z = X + iY$ with independent $X, Y \sim \mathcal{N}(0, 1/2)$, SymPy integrates the exact density $\pi^{-1}e^{-(x^2+y^2)}$ to confirm $\operatorname{Var}(X) = 1/2$, $\mathbb{E}[|Z|^2] = 1$, and $\mathbb{E}[|Z|^4] = 2$.
2. **Exact Wick contraction and cycle-sum identity:** Exhaustive $(n!)^4$ Wick contraction over $(\sigma, \tau, \alpha, \beta) \in S_n^4$ for $n = 1, 2, 3$ confirms $\mathbb{E}[|\operatorname{Per}(X)|^4] = (n+1)(n!)^2$, exact permutation enumeration for $n = 1, \dots, 4$ confirms $\frac{1}{n!}\sum_{\pi \in S_n} 2^{\operatorname{cyc}(\pi)} = n + 1$, and the rising-factorial / Stirling-number identity $\frac{1}{n!}\prod_{j=0}^{n-1}(2+j) = n + 1$ holds identically for all $n = 1, \dots, 50$ — matching Aaronson & Arkhipov's 2010 Lemma 56 proof line-for-line.
3. **Timeline and scoring gap:** Confirms the 16-year gap between Aaronson & Arkhipov (Nov 2010) and the 2026 freeze date, the intermediate 2021 generalization (Nezami, `arXiv:2104.06423`), and the July 2026 full PACC proof (`arXiv:2607.20329`, already cited in `PC-238`'s `sources` and `statement`).

#### 2. Verified primary sources and catalog snapshot

- **S. Aaronson and A. Arkhipov**, *"The Computational Complexity of Linear Optics"*, arXiv:1011.3245 (https://arxiv.org/abs/1011.3245, submitted 14 Nov 2010; STOC 2011; *Theory of Computing* 9, 143–252 (2013)): Subsection *Weak Version of the PACC* (`\label{WEAKPACC}`), **Lemma 56** (`\label{fourthmoment}`): *"$\mathbb{E}[P_n^2] = n + 1$"* (verified directly in `optics.tex`: 55 non-commented shared-counter environments precede `\label{fourthmoment}`, giving exact Lemma 56).
- **S. Nezami**, *"Permanent of random matrices from representation theory: moments, numerics, concentration, and comments on hardness of boson-sampling"*, arXiv:2104.06423 (https://arxiv.org/abs/2104.06423, submitted 13 Apr 2021): generalizes the fourth moment to all $2t$-th moments.
- **F. Koehler and P. K. Leung**, *"Anticoncentration of the Permanent in Ginibre Ensembles"*, arXiv:2607.20329 (https://arxiv.org/abs/2607.20329, submitted 22 Jul 2026; cited in `PC-238`'s `sources`).
- **Accepted submission `#634`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/634, status `Machine-verified`, Grade `C`, `Claim: partial result`; commit `951ebd6185d38f082c6697b1544d10ef01a56947` of `ruoguli/physics-commons-solutions`, `problems/PC-238/submission/Solution.lean` lines 1877–1879; official automated checker verdict `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `accepted 1/1: ['ginibre_permanent_fourth_moment']`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"lean"`
- `statement` (concluding sentences):
  > "Is GPE_× #P-hard under randomized polynomial-time Turing reductions—that is, for every oracle O solving GPE_× on unary precision inputs, does P^{#P} ⊆ BPP^O hold? Because permanent anticoncentration is now established for complex Ginibre matrices, an affirmative answer implies that no classical randomized polynomial-time algorithm can sample ideal dilute BosonSampling output distributions within inverse-polynomial total variation distance unless the polynomial hierarchy collapses."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/634 (accepted `Machine-verified` Grade-C formalization credit preserved in full; automated checker rubric should not award `L4`/`level: A`/`score: 1` for a 2010 published baseline lemma)
