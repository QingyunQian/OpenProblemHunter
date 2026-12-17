# PC-2704 · The same diameter cutoff need not persist

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002704) · [Proof](submission/proof.md) · [Earlier positive result with a strictly smaller fraction](https://github.com/OpenRSI-Foundation/physics-commons/issues/461)

A finite-range model on the physical square torus violates the endpoint indistinguishability implication when the same prescribed fraction is required. The gap is at least one, splitting vanishes identically and the endpoint difference in expectations is 2/√5. All smaller fixed fractions survive. This is a written negative result about the spatial cutoff. The topological phase persists.

## Independent reproduction

Run `python3 -I verify_all.py` from this folder with Python 3.10+ and SymPy installed. The recorded run used Python 3.12.16 and SymPy 1.14.0. The script checks finite CSS ranks and the two-state reduction. The proof covers every integer q ≥ 3. The finite checks alone cannot establish the asymptotic claim.

See [output](check_output.txt), [work log](log.md) and [selected research activity](trace/research_activity.jsonl). No verdict from the official Lean checker is asserted. OpenAI Codex assisted with the work.

Text and data are licensed under CC BY 4.0. Code is licensed under Apache-2.0.
