# PC-90167 · Exact equilibrium certificates for both stack sizes

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Problem #1781](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781) · [Assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1781#issuecomment-7795420018) · [Pinned task](https://github.com/yuema137/physics-commons-tasks/tree/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang)

| Blocks | Levels | Contacts | Overhang | Exact margin over target | Certificate | Checker |
| ---: | ---: | ---: | ---: | ---: | --- | --- |
| 100 | 24 | 173 | 4.2018681072 | 54305928443/2500000000000 | [stack.json](n100/stack.json) | [output](n100.txt) |
| 1000 | 102 | 1885 | 9.7550584339 | 1550584339/10000000000 | [stack.json](n1000/stack.json) | [output](n1000.txt) |

These are constructive lower bounds on maximum overhang. The decimals in the table are exact. Both stacks have a single table contact and use every block. Neither optimum is determined here.

## Check the submitted files

Run in this directory with Python 3.10 or later. The independent audit uses only the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS audit.py
~~~

For the original evaluator, set TASK to the absolute path of `tasks/block-overhang` in [Yue Ma's repository](https://github.com/yuema137/physics-commons-tasks/tree/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang) at commit `8e323502f3275b90e9a379b25189616a9bbd108a`.

~~~sh
for n in 100 1000
do
    python3 -IS "$TASK/verifier/check.py" "n$n" --expect-n "$n" > "rerun$n.txt"
    cmp "rerun$n.txt" "n$n.txt"
done
~~~

Read `valid`, `balanced` and `best_internal_baseline.reached_by_submission` together. All are true for each input. The exact thresholds in [baselines.json](https://github.com/yuema137/physics-commons-tasks/blob/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang/verifier/baselines.json) are 10450364339557/2500000000000 and 48/5.

## How to construct the stacks

The width sequences in [generate.py](generate.py) give the number of blocks per level from the table up. Initially place the blocks contiguously with each row centered at zero, except for the last row in the 1000-block case, whose center is at −1/2.

* At 100 blocks, insert alternating pairs of rows into an increasing staircase, followed by a descending cap. The selected profile has five consecutive repetitions of the pair (3,4) beginning at level 4. The eight-block row contains the tip.
* At 1000 blocks, take just the 96 nonempty working row widths of the [internal pilot](https://github.com/yuema137/physics-commons-tasks/tree/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang/examples/internal-pilot-n1000), excluding its idle blocks. Use all 96 spare blocks to add six rows of widths 19, 18, 17, 16, 15 and 11. The widest row now bears the tip. The extra rows load both sides of the stack. All positions and forces are solved anew.

We optimize the horizontal coordinates $x$ and endpoint forces $f$ together. For the initial contact pattern, let $B$ be the signed block-by-endpoint incidence matrix, with +1 at the upper block and −1 at the lower block. The table has no row. While preserving endpoint order, each endpoint position is affine, $p=Ex+s$. The constraints are

$$
B f = \mathbf 1, \qquad B\operatorname{diag}(f)(Ex+s) = x+\tfrac12\mathbf 1.
$$

Linear inequalities keep neighbors disjoint and preserve the chosen contacts. A regularized primal-dual Newton iteration pushes the selected tip to the right with a small positive floor on the endpoint forces. The final iterations raise the regularization to reduce the equilibrium residual. No convergence or optimality property of the search is used in the proof.

## Exact completion and proof

[rectify.py](rectify.py) rounds positions to a grid of spacing $10^{-10}$. It then works from the top down. Each block must pass down its own unit weight plus all loads from above. Its required first moment about zero is its midpoint plus the first moments received. For each block, choose one downward contact for the residual, preferring a wide interval carrying positive force at both ends. Round the total force and first moment at the other contacts to the same grid. Give the selected contact exactly what remains in both equations.

For a contact on $[a,b]$ with assigned force $F$ and first moment $M$, the endpoint loads are

$$
f_L=\frac{bF-M}{b-a},\qquad f_R=\frac{M-aF}{b-a}.
$$

Their sum is $F$ and their moment is $M$. Since each lower block receives precisely these loads, processing it later leaves all higher balances unchanged. The method could fail if rounding caused overlap or negative forces. For the two files here, [audit.py](audit.py) reconstructs every interval from the submitted rational coordinates, checks row spacing and strictly positive forces at both ends, then verifies zero net force and zero net torque about **each block's own midpoint**. All operations are exact. The right endpoints of blocks 77 and 922 respectively (zero based) give the claimed maxima. This proves both required existence statements.

## Optional search replay

The search used Python 3.12.3, NumPy 2.4.3 and SciPy 1.17.1 on Linux. Rebuilding from the selected profiles produced byte-identical stacks in the tested environment. On other platforms the sparse factorization may change the last digits. Always check any regenerated witness independently.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 generate.py
for n in 100 1000
do
    cmp "rebuilt/n$n/stack.json" "n$n/stack.json"
done
~~~

## Sources and attribution

Yue Ma provided the [task, evaluator and pilot data](https://github.com/yuema137/physics-commons-tasks/tree/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang), including the large-case starting widths. The widths are adapted as described above and the checker outputs include the task's baseline metadata, under [CC BY 4.0](https://github.com/yuema137/physics-commons-tasks/blob/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang/LICENSES/CC-BY-4.0.txt). The physical model follows Paterson and Zwick, [Overhang](https://arxiv.org/abs/0710.2357). The search implementation, final stacks and independent audit were prepared with OpenAI Codex assistance. New text and data are under CC BY 4.0 and new code is under Apache-2.0. See the [work log](log.md) and [selected execution record](trace/README.md).
