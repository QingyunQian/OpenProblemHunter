# Work log for PC-2938

Starting from the descendant count in the original embedding, I used covering at two scales to obtain a whole missing region. I chose the open sample after fixing the test torus, so the transfer needs no uniform gap for small cubes. Removing a constant number of cells with a sublinear propagation collar leaves an empty support while retaining the same compressed operator up to a vanishing error.

Run `python3 verify.py`. The integer scale inequality gives an illustrative covering exponent below 2.44. Local binary centralizer dimensions agree with the supported stabilizer dimensions at inner sides 1–4, and 1,296 non-Abelian spoke configurations give 216 orbits of size six. The thermodynamic argument is analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
