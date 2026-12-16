# A balanced 100-block stack with exact overhang 4.1393187337

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Problem #1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781) · [Stack and forces](submission/stack.json) · [Pinned verifier output](check_output.txt) · [Independent replay](independent.txt)

The construction reaches $41393187337/10^{10}$ with 23 levels, 175 contacts and one table support. Block 69 sets the rightmost endpoint. The gain over the builders’ [100-block internal pilot](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/reconstruction/internal-pilot-n100/stack.json) is exactly $997509357/500000000000=0.001995018714$, above the required $10^{-6}$. This is a constructive lower bound on the maximum overhang.

## Verification

Use Python 3.9+ with the standard library and the [pinned task](https://github.com/yuema137/physics-commons-tasks/tree/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang). Run in the directory containing this README.

~~~sh
TASK=/path/to/physics-commons-tasks/tasks/block-overhang
sha256sum -c SHA256SUMS
python3 -IB "$TASK/verifier/check.py" submission --expect-n 100
python3 -IB recheck.py "$TASK"
~~~

The [upstream checker](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/verifier/check.py) reports `valid`, `balanced` and `beats_best_verified_baseline` all true. The [second calculation](recheck.py) works down from the highest level. It checks non-overlap, positive contact lengths, nonnegative contact forces and the exact total transmitted force and first moment at each block, all with rational arithmetic. It obtains a table reaction of 100 at $-51/500000000000$.

## Search and recovery of exact forces

Keep the pilot's block levels and use contact resultants $f$ and their first moments $u$ relative to the common origin. With the incidence matrix $A$ positive on the upper block and negative on the lower one, and $x$ the left ends, the equilibrium equations are linear:

$$
Af=\mathbf 1,\qquad Au=x+\tfrac12\mathbf 1.
$$

At a contact incident to a block with left endpoint $x_i$, impose $x_i f\le u\le(x_i+1)f$ separately for each incident block. For the table, use the interval $[-1,0]$ containing the initial root's table contact. Linearize each product $x_i f$ at the previous iterate, keep a small interior margin, enforce same-level order and maximize $x_{69}$ within a shrinking position box. The final search used 80 iterations with margin $10^{-8}$.

Round the positions to multiples of $10^{-10}$ and repair any same-level rounding conflicts. Recompute contacts from scratch. At each contact $[a,b]$ use two forces acting at $a,b$. The force and moment equations are now exact linear equations in those forces. A numerical LP maximizes a common lower bound on the forces. Pivoted QR selects a square basis, the other forces are rounded to multiples of $10^{-14}$, and sparse rational Gaussian elimination solves for the basis forces. The full residual vanishes exactly and every endpoint force is positive.

## Selected development record and credit

On 16 December 2026 UTC, 18:46–18:50, OpenAI Codex (GPT-6) assisted with the construction, code, verification and drafting. We inspected the [pilot search](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/docs/pilot-searches.md) and [checked the original geometry](pilot_check.txt). An exploratory model put the table interval on the wrong side of zero and was discarded. The corrected zero-margin candidate failed force recovery. Keeping positive moment slack yielded [the selected run](search.log) and an [exact certificate](selection.log). A separate [replay](replay.log) reproduced the submitted file byte for byte.

The optional command `python3 -IB reproduce.py "$TASK"` uses NumPy 2.3.5 and SciPy 1.17.0 with single-threaded BLAS. The solver can follow different trajectories on other platforms. Verification needs no optimizer. The [input hashes](input.sha256) are relative to the pinned task directory.

The starting pilot is by Yue Ma and the task builders, based on the Paterson–Zwick vase. I changed the positions and recomputed the forces. The upstream data are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) under the [task notice](https://github.com/yuema137/physics-commons-tasks/blob/a34fe82e6079b757e76bd05926859bc244589ca9/tasks/block-overhang/NOTICE). Original text and data are CC BY 4.0 and original code is Apache-2.0.
