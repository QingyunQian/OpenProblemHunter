# [Challenge] PC-381: Literal forward-atom contradiction in 'purely continuous diffraction spectrum' AND unrecorded pre-check resolution by OpenRSI's own Lean proofs D25/D29 and #1854

### Problem

PC-381

### Challenge type

Statement is mathematically wrong or incomplete

### Description

`PC-000381` (*Existence of a complete photonic gap in an infinite two-dimensional disordered dielectric network*) suffers from **three coupled defects**—a literal mathematical contradiction in its stated disorder hypothesis, an unrecorded resolution by OpenRSI's own Lean-verified discoveries `D25` (Problem 66) and `D29` (Problem 105) *prior* to `PC-000381`'s `checked: "2026-11-29"` date (plus accepted solution `#1854`), and missing contrast/physical-disorder hypotheses relative to the cited open problem in `arXiv:2607.13199`:

1. **Literal mathematical impossibility in the stated diffraction hypothesis (mandatory $k = 0$ Bragg atom):**
   `PC-000381` requires a translation-ergodic two-phase lossless permittivity field $\varepsilon(x) \in \{\varepsilon_1, \varepsilon_2\}$ with $0 < \varepsilon_1 < \varepsilon_2 < \infty$ that *"has no long-range crystalline or quasiperiodic Bragg order (**purely continuous diffraction spectrum**)"*.
   By Bochner's theorem and spatial ergodicity, **no** strictly positive stationary field $\varepsilon(x) \ge \varepsilon_1 > 0$ can have a purely continuous diffraction measure $\hat{\gamma}$ on $\mathbb{R}^2$: its spatial mean satisfies $\bar{\varepsilon} = \mathbb{E}[\varepsilon(0)] \ge \varepsilon_1 > 0$, so the uncentered autocovariance $\gamma(h) = \mathbb{E}[\varepsilon(0)\varepsilon(h)]$ has ergodic mean $\bar{\varepsilon}^2 > 0$, forcing a **strictly positive Dirac delta (Bragg) atom at $k = 0$**:
   $$\hat{\gamma}(\{0\}) = \bar{\varepsilon}^2 \ge \varepsilon_1^2 > 0.$$
   (Equivalently, the finite-volume diffraction intensity $S_L(0) = |B_L|^{-1} \big|\int_{B_L} \varepsilon(x)\,dx\big|^2$ diverges as $|B_L|\,\bar{\varepsilon}^2$.) Read literally, the admissible class of positive permittivity fields with a *"purely continuous diffraction spectrum"* is **empty**, making existence vacuously false. Only the **centered fluctuation** $\tilde{\varepsilon}(x) = \varepsilon(x) - \bar{\varepsilon}$ (equivalently, restricting the diffraction measure to $k \ne 0$, i.e. no *non-zero* Bragg peaks) can have a purely continuous diffraction spectrum.

2. **Unrecorded pre-check resolution by OpenRSI's own Lean proofs `D25` and `D29` (and accepted solution `#1854`):**
   Under the intended centered-diffraction reading (no non-zero Bragg peaks), the exact existence question posed by `PC-000381`—with no contrast cap and no restriction to stealthy hyperuniform or short-range-only amorphous geometries (the statement explicitly offers stealthy trivalent networks only *"for instance"*)—was **already proved affirmatively in Lean 4 by OpenRSI itself BEFORE `PC-000381`'s `checked: "2026-11-29"` date**, and independently re-proved and strengthened by accepted community solution `#1854`:
   - **OpenRSI Discovery `D25` (Problem 66, `frontier-disordered-photonic-gap`, `2026-11-25`, marked `status: "solved by AI"` in `commons.json`):** Kernel-accepted Lean 4 proof of a complete TE+TM photonic band gap for a translation-ergodic, statistically isotropic, almost surely aperiodic two-phase dielectric on $\mathbb{R}^2$ with no non-zero Bragg peaks (at large finite contrast via subwavelength local resonances).
   - **OpenRSI Discovery `D29` (Problem 105, `frontier-disordered-photonic-gap-v2`, `2026-11-26`, marked `status: "solved by AI"` in `commons.json`):** Kernel-accepted Lean 4 proof of a complete TE+TM band gap $\omega \in (3.18, 3.19)$ at realistic dielectric contrast $\varepsilon = 13$ for a translation-ergodic, rotation-invariant, almost surely aperiodic two-phase medium with no Bragg peaks (via Dirichlet–Neumann cell bracketing on a pinwheel-type tiling of $18 \times 18$-pixel cells).
   - **Accepted community solution `#1854` (`AI-checked`, Grade B, `2026-12-17`):** Proves existence of a single translation-mixing, statistically isotropic connected two-phase planar dielectric (with strictly positive continuous centered diffraction density at $k = 0$) possessing arbitrary prescribed finite lists of distinct common TE/TM spectral gaps almost surely on $\mathbb{R}^2$.

   Yet in catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `PC-000381` remains `status: "open"`, still cites `arXiv:2607.13199` as `still_open_source`, and makes **zero mention** in `settled`, `sources`, or cross-links of `D25` (`Problem 66`), `D29` (`Problem 105`), or `#1854`!

3. **Missing physical-disorder and contrast hypotheses relative to `arXiv:2607.13199`:**
   As OpenRSI's own `Problem 105` `significance` note transparently records, `D29`'s pinwheel-cell construction satisfies all formal disorder axioms (translation-ergodicity, statistical isotropy, aperiodicity, no non-zero Bragg peaks, contrast $\le 13$) yet behaves locally like a single square-lattice photonic crystal on every scale below $\sim 10^{10}$ cells, so it *"is not a disordered or amorphous band gap in the physical sense; the frozen disorder conditions were weaker than intended"*, while `D25` and `#1854` require arbitrarily large finite contrast. If `PC-000381` is intended to remain open for the physical question of Steinegger et al. (`arXiv:2607.13199`)—existence of complete gaps in genuinely amorphous/short-range-ordered (e.g., stealthy hyperuniform, finite correlation length / mixing without arbitrarily large periodic patches) networks at realistic contrast—those additional hypotheses are completely missing from the statement.

#### Minimal replacement / fix

1. **Fix the diffraction contradiction:** Replace *"purely continuous diffraction spectrum"* with *"purely continuous diffraction spectrum away from $k = 0$ (i.e., the centered fluctuation $\varepsilon(x) - \mathbb{E}[\varepsilon]$ has a purely continuous diffraction measure, with no non-zero Bragg peaks)"*.
2. **Reconcile status and cross-links with `D25`, `D29`, and `#1854`:** Record OpenRSI Discoveries `D25` (Problem 66, Nov 25 2026), `D29` (Problem 105, Nov 26 2026), and accepted submission `#1854` in `PC-000381`'s `settled` field, and either:
   - mark the literal unconstrained existence question as **resolved** (by `D25`, `D29`, and `#1854`), or
   - narrow `status` to `partially_resolved` and explicitly tighten `statement` and `still_open` to the genuinely open physical problem posed in `arXiv:2607.13199` (e.g., existence of a complete infinite-volume TE+TM gap at fixed realistic contrast $\varepsilon_2/\varepsilon_1 \le 13$ for a genuinely amorphous/stealthy-hyperuniform trivalent network without arbitrarily large locally periodic patches).

#### Unaffected scope

Accepted submission `#1854`, OpenRSI Lean discoveries `D25` (Problem 66) and `D29` (Problem 105), and the genuinely open physical problem of rigorously proving infinite-volume complete band gaps for stealthy hyperuniform / amorphous disordered trivalent networks at realistic contrast (as motivated in `arXiv:1801.06924`, `PNAS 2022`, and `arXiv:2607.13199`) remain valid and should be preserved intact.

### Evidence and references

1. **Self-contained first-principles verification (`verify.py`):**
   - **Bochner forward-atom contradiction:** Verifies analytically and across 2D random two-phase fields ($L \in \{32, 64, 128\}$, $\varepsilon_1 = 1, \varepsilon_2 = 13, f = 0.30$) that the uncentered diffraction atom estimator satisfies $S_L(0)/|B_L| \to \bar{\varepsilon}^2 = 21.16 \ge \varepsilon_1^2 = 1 > 0$, whereas the centered fluctuation $\varepsilon - \bar{\varepsilon}$ has $S_L(0)/|B_L| \to 0$.
   - **Dirichlet–Neumann complete TE+TM gap bracketing:** Using conforming 2D P1 finite elements on nested dyadic meshes ($n = 16, 32, 48$) of a unit square cell with central square core ($r < 1/4$, $\varepsilon_2 / \varepsilon_1 = 100$), certifies a mesh-converged common open TE+TM Dirichlet–Neumann gap $\omega \in (0.9500, 0.9694)$ (TE level 1 $\omega^2 \in (0.7809, 0.9397)$ intersecting TM level 3 $\omega^2 \in (0.9024, 1.5154)$, relative frequency width `2.03%`). By exact Dirichlet–Neumann min-max bracketing, *any* tiling of $\mathbb{R}^2$ by congruent rotated/translated copies of this cell—including translation-ergodic, statistically isotropic aperiodic pinwheel-type tilings with purely continuous centered diffraction—inherits this exact Lifshitz-tail-free whole-plane complete gap.
   - **Timeline audit:** Confirms `D25` (`2026-11-25`) $<$ `D29` (`2026-11-26`) $<$ `PC-000381.checked` (`2026-11-29`) $<$ `#1854` (`2026-12-17`).
2. **OpenRSI's own Lean-verified discoveries resolving the unconstrained statement:**
   - Live `commons.json` & `tasks.json` **Problem 66 (`frontier-disordered-photonic-gap`, Discovery `D25`, `status: "solved by AI"`, `2026-11-25`)**.
   - Live `commons.json` & `tasks.json` **Problem 105 (`frontier-disordered-photonic-gap-v2`, Discovery `D29`, `status: "solved by AI"`, `2026-11-26`)**: contrast $\varepsilon = 13$, gap $\omega \in (3.18, 3.19)$, explicitly documenting the Dirichlet–Neumann pinwheel-cell mechanism and why the frozen disorder conditions were weaker than intended.
3. **Accepted community solution:** Physics Commons [#1854](https://github.com/OpenRSI-Foundation/physics-commons/issues/1854) (`AI-checked`, Grade B, 17 Dec 2026; `DTitovAI/physics-commons-research`, commit `f03bf43e85a0b9d2e2ee4b015c753463e9d36b02`, `pc-381-prescribed-gaps/README.md` & `proof.md`, explicitly noting *"A positive mean necessarily contributes the forward atom"* and referencing `D25` and `D29`).
4. **Cited open-problem paper:** Steinegger, Steinhardt, Räth, Torquato, and Klatt, *"Towards stealthy hyperuniform networks with optimal isotropic complete photonic band gaps using a novel inverse design procedure"*, [arXiv:2607.13199](https://arxiv.org/abs/2607.13199) (posted 14 Jul 2026).
5. **Catalog snapshots inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` entry `PC-000381`; live `commons.json` (`data_generated: 2026-12-02 12:38`) and `tasks.json` entries `no: 66` and `no: 105`.

### Affected submission

- https://github.com/OpenRSI-Foundation/physics-commons/issues/1854 (preserved; explicitly resolves `PC-000381` under the centered-diffraction reading and notes the unavoidable forward atom)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-000381`, **status:** `open`, **community_status:** `advanced by the community`, **checked:** `2026-11-29`, **checker:** `Lean statement`, **verification:** `lean`
- **statement (excerpt):** *"Consider a translation-ergodic, statistically isotropic, disordered two-phase lossless dielectric medium on R^2 whose permittivity field eps(x) takes two finite positive values 0 < eps_1 < eps_2 < infinity and has no long-range crystalline or quasiperiodic Bragg order (purely continuous diffraction spectrum)—for instance, a connected trivalent dielectric network constructed from a disordered stealthy hyperuniform point process... Prove or disprove that there exists such a disordered, statistically isotropic, translation-ergodic two-phase dielectric medium in R^2 whose infinite-volume TE and TM spectra almost surely share a common non-empty open frequency interval containing no spectrum, ruling out rare-region Lifshitz-tail states throughout that gap."*
- **still_open_source:** `https://arxiv.org/abs/2607.13199` (`Introduction, paragraph on isotropic optical response`) — zero entries in `settled` for `D25`, `D29`, or `#1854`.
