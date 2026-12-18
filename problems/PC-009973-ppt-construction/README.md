# PC-9973 · Partial result: witness-based algebraic parameterization of bipartite PPT-entangled states with a fixed-size block-positivity certificate

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Problem in the reviewed addition](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/498.json) · [Partial-result proof and parameter instructions](proof.md) · [Research record](log.md) · [Timed excerpts](trace/README.md)

**Claim (Partial result):** An exact witness-based real-algebraic parameterization with a fixed-size block-positivity polynomial certificate covering all bipartite PPT-entangled states in every finite local dimension pair $(m, n)$. A pair of supports determines an extreme PPT atom by an injective linear system (§2). Two positive kernel forms $(P, Q)$ at a reference atom carry a fixed-size polynomial remainder certificate (§3) that is equivalent—by the completeness lemma in §3—to the product-state witness inequality $\langle a \otimes b, G(a \otimes b)\rangle \ge 1$ for $G = P + Q^\Gamma$. These forms determine crossing points between atoms (§4), and free squared weights on the indicated atoms and crossing points yield PPT-entangled states with $\operatorname{Tr}(G\rho) < 1$ (including singular boundary targets in §5).

**Scope limitation:** Because entanglement of every output is certified solely through the witness inequality $\operatorname{Tr}(G\rho) < 1$—where the existential polynomial data of §3 encode the universal condition $G - I \ge 0$ on product vectors rather than giving a witness-free structural mechanism forcing entanglement—this construction is framed as a **partial result** (an exact witness-based parameterization with a fixed-size block-positivity certificate). A witness-free constructive parameterization solving `PC-9973` in full remains open. Note also that the separation argument in §5 is used only for surjectivity, and recovering parameters efficiently from a target matrix is outside the claim.

## Reproducing the concrete two-qutrit example

Run with Python 3.12, standard library only and assertions enabled.

~~~sh
python3 -IB check.py
~~~

Compare with [check_output.txt](check_output.txt). The example in §7 uses a determinant bound for its kernel form. The script checks both the rational support equations and an independent modular rank certificate. It checks trace, partial transpose, ranks and scores on the six rank examples. The general coverage theorem is analytic and does not depend on this example.

The [proof](proof.md) links the prior extremality criterion, canonical witness form, gradient-ideal background and Tiles construction. Text and data CC BY 4.0. Code Apache-2.0. AI-assisted work using OpenAI Codex.
