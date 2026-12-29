# Replay and dated work record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Replay

Run **sh reproduce.sh** in this directory with a C++20 g++ supporting signed 128-bit integers and Python 3, assertions enabled. The [wrapper](reproduce.sh) uses one CPU, compiles with warnings as errors and signed overflow trapping, runs the [prior comparison](prior.cpp) and [terminal integration](survival.py), and compares the results byte for byte with [the recorded output](verified.txt). It needs the [control table](shape_table.h) and no external numerical data, libraries or network service. Floating-point Newton iterations in the integration only suggest roots for independent integer inequalities.

The first check covers all four-letter priors on 501 control nodes, with analytical interpolation bounds described in [the certificate](certificate.md). The last prior check is a negative control. Increasing $\omega$ by $0.005$ at $z=1/2$ makes the local expression strictly positive on a specified four-letter prior. The second check uses a mesh of denominator 800000 for the two terminal statistics and evaluates the endpoint entropies. The [proof](proof.md) covers the analytical reduction, including the application of Lyu and He's syndrome comparison. The verifier checks numerical inequalities used by that proof. It does not locate the true transition.

## Development runs on 29 December 2026 UTC

These first runs used a coarser exploratory grid. An endpoint rounding choice in them was corrected before using the numerical bounds for the theorem. Only the final runs below are used.

The computations used a remote CPU at idle scheduling priority. No GPU was used.

* By 13:26, separating the speeds of full-site disclosure and binary decay suggested keeping the entire odd series. An exploratory formula for the local series had an extra factor of two on one mutual information term. The direct expansion over twelve ordered pairs corrected this by 13:27. The final proof includes the expansion.
* At 13:28–13:35, optimizations over sampled priors explored faster disclosure. Taking the three small prior weights equal missed witnesses with unequal weights. Tests of a bound by separate pair maxima lost too much. This motivated retaining the whole triangle of tail proportions.
* At 13:41–13:50, optimizing two speeds moved the sampled maximum away from a point mass. Combined tests used the total tail probability and all three proportions. The initial table used the resulting parameters, with a uniform decrement of $0.0004$ in $\omega$ for certification. The exploratory optimization is unnecessary for checking the result.
* At 13:54–13:55, a floating-point pretest of the curvature bounds and the terminal integrals suggested the endpoint $p=0.15375$. At 13:58:05–13:58:14 an integer prior check passed. The negative control was subsequently strengthened to compute a positive lower bound directly.
* At 14:01:54–14:02:02, the directed integration passed. The two lower margins in units of $10^{-19}$ were 945106221636219 and 1240080707040456.
* At 14:02:34–14:03:18, a fresh C++20 build with signed overflow traps verified all 27861 joint nodes and 4601116 triangle visits. The largest accepted upper endpoint after interpolation penalties was $-3069278/2^{48}$. The negative control gave a lower endpoint $412097731843/2^{48}$ for (7).
* At 14:11:06–14:11:20, the [wrapper](reproduce.sh) rebuilt and replayed both checks with g++ 13.3.0 and Python 3.12.3. Output matched the initial exploratory record byte for byte.

## Final checks on 29 December 2026 UTC

* At 14:21–14:55, refinement used 800 control intervals per unit bias, a quadratic mesh with parameter 192 for total tail mass, and a signed node-dependent adjustment of the disclosure speed. The input to the final certificate consists entirely of the 26 rows and 501 adjustments.
* At 14:55 the low-bias source bound in the development version was corrected to take the right endpoint for the leading factor of $z$ and the left endpoint for its survival factor. The directed mesh denominator increased to 800000. The old endpoint estimates play no role.
* At 14:55:35–14:56:10 an integer run with the corrected source passed at cells 635945 and 635946. The next higher error at cell 635944 did not pass the first margin with this test. No conclusion on attainability follows from failure of a sufficient test.
* At 14:57:28–14:58:05 a fresh build with overflow traps reproduced the two margins at both endpoints. At 15:01:24–15:02:30 a separate build with undefined behavior sanitization and no sanitizer recovery and a new integration with the strengthened base $0.523$ produced the [final record](verified.txt). The prior check visited 19551349 triangles over 83667 pairs of bias and mass nodes. After all interpolation penalties the largest upper endpoint on the retained leaves was $-17895/2^{48}$. The direct negative control had lower endpoint $443423840204/2^{48}$.

OpenAI Codex assisted with mathematical development, numerical checks and writing. This is a partial record of the work.
