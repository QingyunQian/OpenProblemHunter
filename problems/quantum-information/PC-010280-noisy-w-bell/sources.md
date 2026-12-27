# Sources, search and verification for PC-010280

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope and provenance

* [Designolle, Iommazzo, Besançon, Knebel, Gelß and Pokutta, **Improved local models and new Bell inequalities via Frank-Wolfe algorithms**, Appendix E.4](https://arxiv.org/pdf/2302.04721) provide the pentakis dodecahedron design and the analytical upper bound in (E16), about 0.548236. The corrected lower bound there is 0.491051. The present test retains the pole and fivefold symmetry and changes the heights. It was obtained by reoptimizing the separating inequality as well as the directions.
* [Von Selzam and Marquardt, **Discovering Local Hidden-Variable Models for Arbitrary Multipartite Entangled States and Arbitrary Measurements**](https://arxiv.org/abs/2407.04673) provide background on the numerical approach to learning local response functions. No learned response or estimate from it enters this proof.
* The Commons record also cites [Zenodo 24885516](https://doi.org/10.5281/zenodo.24885516) for a proposed all-projective lower bound near 0.4964. I could not retrieve this record in the source check and have not validated that lower-bound claim. It concerns the opposite side of the interval. The present argument uses only the definition of the noisy W state and the independent finite Bell witness.
* A targeted literature check for the W-state Bell threshold, the 16-setting result and the value 0.548236 did not identify a tighter published upper bound. This is a comparison to the result explicitly cited above, with no exhaustive priority claim.

## Reconstructing the search

The search is heuristic. Its outcome can be checked independently from the 130 integers in [verify.py](verify.py). The following parameters describe how to repeat the optimization, which can give slightly different coefficients under changes in tie breaking or solver version.

1. Use the 130 orbits in [the proof](proof.md). At a candidate triple of heights compute the 130 pure W correlators $q_o$, one per representative. For a deterministic triple compute $r_o$ by averaging the sign products over each orbit $o$. Index 0 always gives +1.
2. Search for orbit totals $y_o$ by maximizing $q\cdot y$, subject to $-4\le y_o\le4$ and $r\cdot y\le1$ for each row already found. Start with an empty row pool. I used Python, NumPy 2.4.3 and scipy.optimize.linprog from SciPy 1.17.1, method highs with one thread and primal and dual feasibility tolerances $10^{-9}$.
3. At each LP solution, form tensor entries $y_o/|o|$. Initialize two independent random 16-sign words per trial. The best response for a third word takes the sign of each free linear coefficient, assigning −1 at a tie. Rotate the parties and repeat up to 18 steps, then optimize the final party. Start with 600 trials. If fewer than four distinct violations occur, rerun with 6000. Add rows exceeding $1+10^{-8}$, deduplicating within each batch by score rounded to ten places. When the old pool exceeds 1140 rows keep only the 520 highest scores before appending.
4. Once no violating row appears, maximize $q(z)\cdot y$ over the three heights using scipy.optimize.minimize on the negative score, bounds [0.001,0.999]. Reuse the row pool with the new heights until the change in objective is below $10^{-8}$. The final run started with NumPy default_rng seed 1674 and heights (0.80892925, 0.46237420, 0.20720825), found in an earlier search from the pentakis geometry. It returned heights near (0.82229188, 0.48414080, 0.23045319) and reciprocal score near 0.54772577.
5. Round each height to a millionth and the entries $2\cdot10^8 y_o/|o|$ to the nearest integer. The random oracle is then discarded. In particular the LP normalization is no longer assumed to be a local bound.

## Verification record

The standalone verifier ran on one remote CPU thread. The NumPy enumeration checked 7072 first-party representatives times 65536 second-party words, 463470592 pairs in all. It maximized the third response analytically. The signed int32 calculation passed the coefficient norm check at 1850996729. The local maximum was 200000083. The pure-Python Gray-code enumeration agreed for all 65536 second-party words at each of representative indices 0, 1, 217, 3003 and 7071. The complete slow fallback was not needed.

The interval calculation used integer square roots and exact integer operations. The two numerators over $12\cdot10^{54}$ were

~~~
4381754281256177207181611320578251551735672237421142031121069880
4381754281256177209484100063621736978708433595008085696751768440
~~~

The floor of $10^8 L/Q_-$ was 54772605. The strict comparison with 54772606 passed.

## AI assistance

OpenAI Codex assisted with literature checks, the symmetry reduction, numerical candidate search, the integer verifier, remote verification and drafting. The proof relies on the stated finite calculation and explicit moment identities. The search itself is unnecessary for checking the bound.
