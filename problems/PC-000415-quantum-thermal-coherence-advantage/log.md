# Investigation & Verification Log — PC-000415

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 21 cited sources—including all three posing sources (`Quantum` **9**, 1878, 2025; `Quantum Sci. Technol.` **11**, 012501, 2026; `Nat. Commun.` **17**, 6054, 2026) and 18 foundational quantum-thermodynamics references—verifying titles, authors, volumes, pages, and DOIs against CrossRef/arXiv/journal pages.
2. **Complete Necessary & Sufficient Classification (Theorems 1–7):**
   - Formulated the extended machine boundary $\mathcal{M}_{\mathrm{ext}} = S \cup \mathcal{A}_{\mathrm{prep}} \cup C$ charging 100% of preparation, control/STA dissipation, and explicit thermal clock heat across three classical benchmark tiers (**C1**, **C2**, **C3**) (Theorem 1).
   - Proved three sharp no-go theorems covering prepared-coherence Carnot restoration and secular penalties (Theorem 2), quantum Otto inner friction and the exact two-threshold STA hierarchy (Theorem 3), and weak-coupling steady-state classical emulability with the 4-level NIC counterexample (Theorem 4).
   - Constructed and proved three strict full-cost coherent-advantage regimes: persistent-coherence two-stroke engine/fridge beating **C1** and **C2** with $W_{\mathrm{prep}}=0$ and coherence-activated operation (Theorem 5), collective $N$-qubit superradiant Dicke engine/fridge with local dephasing $\gamma_{\mathrm{loc}}>0$ and $O(\ln N/N)$ Landauer restoration overhead verified in full $16$-dim closed-cycle Lindblad dynamics (Theorem 6), and an autonomous 3-qubit single-shot refrigerator coupled to an explicit $D$-step thermal clock beating even **Benchmark C3** ($p_{\mathrm{swap}}^{\mathrm{cl}}\le 1/2$) in the exact $64D$-dim joint master equation (Theorem 7).

## Independent Audit & Replay

- Audited all 21 references against CrossRef/arXiv/journal pages, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error::SyntaxWarning -B verify_all.py` from scratch across all 6 symbolic and numerical modules with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
