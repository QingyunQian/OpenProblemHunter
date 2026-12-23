# PC-90126 (Partial Result): Torus Dimer Winding $`e`$-Positivity

This folder contains our **partial result** submission for Physics Commons problem **PC-90126** ([Issue #1707](https://github.com/OpenRSI-Foundation/physics-commons/issues/1707), P. Pylyavskyy's Toric Line Conjecture, `arXiv:2612.21013v1` Conjecture 1.3).

## Revision for [the review of #2007](https://github.com/OpenRSI-Foundation/physics-commons/issues/2007#issuecomment-7798119217)

Theorem 1 now retains oriented vertexless loops under both local moves. Step 4 takes the vertical slice after combining all components. Step 3 supplies a separate short-face argument on the torus. The theorem statements and the scope of the partial result are unchanged.

[Loop checks](check_loops.py) run inside the main verifier and also independently with the Python standard library. They include the reviewer's square, an exterior edge closing a bigon, transverse loops with a graph component, and wrong-rule controls. [Standalone output](loop_output.txt).

## Summary of Proved Results

1. **Theorem 1 (Complete $r = 3$ Reduction to Twisted Honeycombs):** Reduces the entire $r = 3$ conjecture for arbitrary bipartite graphs embedded without crossings on $\mathbb{T}^2$ and arbitrary 3-regular overlays to all-$`1`$ slices of twisted honeycombs $`H(\Lambda) = \mathbb{H}/\Lambda`$, via Kuperberg local 3-color rules preserving the full 6-variable torus polynomial $`Z_H(x, y)`$ inside contractible disks, bridge absence, Euler's formula on $\mathbb{T}^2$, and `arXiv:2611.29860` Proposition 3.5 for non-cellular annular leaves.
2. **Theorem 2 (Exact All-$`d`$ Proof for 3-Column Twisted Honeycombs $`H(3, c, d)`$):** Proves strict $`e`$-positivity for every $c \in \{0, 1, 2\}$ and every $d \ge 1$ via an exact $2 \times 2$ Cardano transfer-matrix factorization ($`\operatorname{tr}(T_u) = 2u`$, $`-\det(T_u) = e_2 + e_1 u + 2u^2`$ for $`u^3 = e_3`$) and positive Cayley–Hamilton recurrence $`t_d = 2u\,t_{d-1} + (e_2 + e_1 u + 2u^2)t_{d-2}`$.
3. **Theorem 3 (Disproof of Term-by-Term Affine KL $`e`$-Positivity):** Shows via Lemma 3.6 of `arXiv:2612.21013v1` that individual extended affine Kazhdan–Lusztig basis traces $`\operatorname{tr}_{\mathcal{V}_x}(C_w(1)/|P|)`$ fail $`e`$-positivity already at $r = 3, k = 1$ ($`s_{(2,0,0)} = e_1^2 - e_2`$, $`s_{(2,1,0)} = e_1 e_2 - e_3`$).
4. **Structural Barriers & Search:** Documents the embedding of Stembridge's 1992 Interval-Product Conjecture (`arXiv:2611.29860` Theorem 1.5, open 34 years for $`r \ge 5`$) into $\mathbb{T}^2$, identifies the remaining $r = 3$ gap ($`k \ge 2`$ twisted honeycombs), and summarizes $`>400{,}000`$ exact computational checks with $0$ counterexamples.

## Files

- [`proof.md`](proof.md): Complete self-contained proofs of Theorems 1–3, barrier analysis, and search summary.
- [`verify_all.py`](verify_all.py): Python 3 verification script (standard library + `sympy`) verifying all symbolic identities, all 9 brute-force cross-checks $`H(3, c, d)`$ ($`c \in \{0,1,2\}, d \in \{2,3,4\}`$), the full 6-variable Kuperberg identity on Pylyavskyy's cube, the affine KL counterexamples, and negative controls.
- [`verification_output.txt`](verification_output.txt): Exact stdout from running `python3 verify_all.py`.
- [`log.md`](log.md): Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted AI working trajectory.

## Reproducing the Verification

```bash
python3 verify_all.py
```

The main script requires SymPy. To run the loop checks alone use `python3 check_loops.py`. The finite tests supplement the written proof.
