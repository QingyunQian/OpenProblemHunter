# [Challenge] PC-289: Registered Lean statement `quantumEmbedding_of_reversibleCorrelation` omits antiunitary conjugations, making it false on standard two-qubit quantum theory and rejecting `#64`

### Problem

PC-289

### Challenge type

Checker rejects a correct submission

### Description

`PC-289` (`checker: "Lean statement"`, `verification: "lean"`) asks whether every finite-dimensional locally tomographic composite GPT with compact pure-state-transitive local symmetry groups and genuine reversible correlation creation admits an injective affine product-preserving quantum embedding. Both `PC-289`'s own catalog `statement` (*"represented by unitary conjugations, or unitary/antiunitary conjugations if full state-space symmetries are included"*) and its updated `still_open` field (*"allowing unitary/antiunitary symmetries, without Bloch-ball or continuity assumptions"*) explicitly allow **unitary or antiunitary** conjugations when the full state-space symmetry group is included (as required by Wigner's theorem and noted in the posed source, IQOQI Vienna Open Quantum Problem 42).

Yet `PC-289`'s registered `Lean statement` (`quantumEmbedding_of_reversibleCorrelation`) has a two-fold formalization defect in `QuantumEmbedding.intertwines` (reproduced verbatim in `#64`'s `submission/Solution.lean`, lines 78–83):

```lean
structure QuantumEmbedding (S : StateSpace i) (h : Type) [Fintype h] [DecidableEq h] where
  map : Vec i →ₗ[ℝ] Matrix h h ℂ
  density : ∀ x ∈ S.states, (map x).PosSemidef ∧ (map x).trace = 1
  intertwines : ∀ w ∈ S.reversibles, ∃ U ∈ unitary (Matrix h h ℂ),
    ∀ x ∈ S.states, map (w x) = U * map x * Uᴴ
  injective : Function.Injective map
```

1. **The registered `Lean statement` omits antiunitary conjugations, making it provably FALSE even on standard two-qubit quantum theory.** Taking standard qubit density spaces $D(\mathbb{C}^2)$ with full state-space symmetry group (including transposition $T : \rho \mapsto \rho^T$) and composite $D(\mathbb{C}^2 \otimes \mathbb{C}^2)$ with both $\mathrm{CNOT}(H \otimes I)$ and whole-system transposition $T$ satisfies every hypothesis of `quantumEmbedding_of_reversibleCorrelation` (`HasCompactReversibles`, `PureStateTransitive`, `CreatesCorrelations`). Yet no finite-dimensional product-preserving embedding $c(x \otimes y) = a(x) \otimes b(y)$ can implement both $T$ and $V = \mathrm{CNOT}(H \otimes I)$ by unitary conjugation alone: unitary conjugation preserves ordered triple traces, so implementing $T$ unitarily forces $\operatorname{Tr}(a(X)a(Y)a(Z)) = 0$ and $\operatorname{Tr}(c(XX)c(YY)c(ZZ)) = 0$, whereas implementing $V^\dagger (\cdot) V$ unitarily forces $\operatorname{Tr}(c(XX)c(YY)c(ZZ)) = -\operatorname{Tr}(a(Z)^2 a(I))\operatorname{Tr}(b(I)b(Z)^2) < 0$ — contradiction $0 < 0$ in every finite target dimension.
2. **The automated checker rejects the Lean-verified disproof `#64` (and targets a false proposition out of sync with `still_open`).** Submission `#64` (`Community-reviewed`, Grade B; independently confirmed by community reviews `#1404` and `#1662`) proved `two_qubit_counterexample : HasCompactReversibles qubitSystem ∧ PureStateTransitive qubitSystem ∧ CreatesCorrelations qubitComposite ∧ ¬ EmbedsIntoQuantum qubitComposite` in Lean 4 against the registered types, using only standard axioms. Because the automated checker exclusively tests the false affirmative target `quantumEmbedding_of_reversibleCorrelation` (and crashed with `error: Child exited with 134` on attempts 2 and 3), `#64` received `{"valid": false, "level": null, "milestone": null, "score": null}` (`accepted 0/1`). Meanwhile, `PC-289`'s `still_open` field was updated to specify unitary/antiunitary symmetries, leaving `checker: "Lean statement"` directly out of sync with the actual open question.

Please update `PC-289`'s registered Lean formalization so that (a) `QuantumEmbedding.intertwines` permits either unitary or antiunitary conjugation (`map (w x) = U * map x * Uᴴ ∨ map (w x) = U * (map x).transpose * Uᴴ`) — matching `PC-289`'s own `statement` and `still_open` — AND (b) the target theorem accepts either a proof or a counterexample (`P ∨ ¬ P`, matching *"Prove or disprove by counterexample"*), rather than locking the checker to a one-sided affirmative statement. Suggested minimal replacement for `QuantumEmbedding.intertwines` and checker note:

> **Lean `QuantumEmbedding.intertwines` (revised):**
> ```lean
> intertwines : ∀ w ∈ S.reversibles, ∃ U ∈ unitary (Matrix h h ℂ),
>   (∀ x ∈ S.states, map (w x) = U * map x * Uᴴ) ∨
>   (∀ x ∈ S.states, map (w x) = U * (map x).transpose * Uᴴ)
> ```
> **Checker scope note (added):** "The V1 Lean target `quantumEmbedding_of_reversibleCorrelation` restricted `QuantumEmbedding.intertwines` to unitary conjugations only and was refuted in Lean 4 by accepted submission `#64` using standard two-qubit states with whole-system transposition. Under the corrected unitary/antiunitary definition (matching `statement` and `still_open`), standard quantum theory embeds trivially via the identity map, and the open problem asks for a proof or non-quantum counterexample."

This fix preserves `#64`'s accepted `Community-reviewed` Grade-B credit (as well as reviews `#1404` and `#1662`) and aligns the Lean checker with `PC-289`'s actual mathematical problem.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-289/` passes all assertions (exit code 0):

1. **Exact symbolic Pauli and Bell-unitary verification:** With $V = \mathrm{CNOT}(H \otimes I)$, SymPy verifies $V^\dagger V = I_4$, reduced purity $\operatorname{Tr}(\rho_A^2) = 1/2 < 1$ on $V|00\rangle$ (genuine correlation creation), exact conjugations $V^\dagger(XX, YY, ZZ)V = (ZI, -ZZ, IZ)$, and exact transposition action $T(XI, YI, ZI) = (XI, -YI, ZI)$.
2. **Arbitrary-dimension ordered-triple-trace contradiction:** Across 600 random positive-semidefinite pairs $(P, Q)$ in dimensions $2$–$8$ (half with singular $S = P + Q$), $S = a(I)$ and $D = a(Z) = P - Q \ne 0$ satisfy $S \pm D \succeq 0$ and $\operatorname{Tr}(D^2 S) \ge \sum_i |\lambda_i(D)|^3 > 0$ with zero violations (`min margin = 1.756e-02`, `min ratio = 1.092939 >= 1`). Hence unitary-only intertwining of $T$ forces $\operatorname{Tr}(a(X)a(Y)a(Z)) = 0 \implies \operatorname{Tr}(c(XX)c(YY)c(ZZ)) = 0$, contradicting unitary-only intertwining of $V^\dagger(\cdot)V$, which forces $\operatorname{Tr}(c(XX)c(YY)c(ZZ)) = -\operatorname{Tr}(a(Z)^2 a(I))\operatorname{Tr}(b(I)b(Z)^2) < 0$.
3. **Consistency under unitary/antiunitary intertwining:** On the standard two-qubit identity embedding ($a = b = \mathrm{id}$, $c = \mathrm{id}$), SymPy confirms $\operatorname{Tr}(XYZ) = 2i$, $\operatorname{Tr}(X^T Y^T Z^T) = \operatorname{Tr}(ZYX) = -2i = \operatorname{Tr}(X(-Y)Z)$, and $\operatorname{Tr}(XX \cdot YY \cdot ZZ) = -4 = -\operatorname{Tr}(Z^2 I)\operatorname{Tr}(I Z^2)$, so permitting antiunitary conjugations immediately restores the identity embedding of standard quantum theory.

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#64`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/64, status `Community-reviewed`, Grade `B`, `Claim: Negative result`; commit `46a4b8a8aa2d4782a5d8ed85a50bed98c3860d39` of `youn34756-ship-it/PC-289-F12`, `submission/Solution.lean` lines 78–83 and `two_qubit_counterexample`; official automated checker attempts 2 and 3 returned `{"valid": false, "level": null, "milestone": null, "score": null}` with `accepted 0/1: []; rejected ['quantumEmbedding_of_reversibleCorrelation']` and `error: Child exited with 134`; maintainer comment explicitly confirms the checker targeted the affirmative unitary-only theorem).
- **Independent community reviews `#1404` and `#1662`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/1404 and https://github.com/OpenRSI-Foundation/physics-commons/issues/1662, both confirming `#64`'s two-qubit ordered-trace disproof and noting that allowing antiunitary implementations restores the identity embedding).
- **IQOQI Vienna Open Quantum Problems, Problem 42**, *"Reversible dynamics on composite systems"* (2017, https://oqp.iqoqi.oeaw.ac.at/reversible-dynamics-on-composite-systems/): explicitly notes that in quantum theory *"the set of all symmetries would also contain the antiunitary maps"*.
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"partially_resolved"`
- `checker`: `"Lean statement"`
- `verification`: `"lean"`
- `statement` (concluding sentence):
  > "Prove or disprove by counterexample that (Omega_A, Omega_B, Omega_AB) with its reversible dynamics must admit an injective affine operational embedding into finite-dimensional complex quantum theory D(H_A), D(H_B), and D(H_A tensor H_B) preserving convex mixtures, tensor-product states, and reversible transformations (represented by unitary conjugations, or unitary/antiunitary conjugations if full state-space symmetries are included)."
- `still_open`:
  > "Prove or disprove by counterexample that every finite-dimensional locally tomographic composite GPT with pure-state-transitive local symmetry groups and genuine reversible correlation creation admits an injective affine product-preserving quantum embedding (allowing unitary/antiunitary symmetries, without Bloch-ball or continuity assumptions)."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/64 (accepted credit preserved in full; automated Lean checker rejected its verified negation with `valid: false` and SIGABRT exit 134 because the registered Lean target omits antiunitary conjugations)
