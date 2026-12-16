# PC-90026 · Exact rational IMEX-SSP verifier

This checker verifies exact rational dual trees for PC-90026 at $K=1/10$. The trees exclude $r=1/2$ for $(4,3)$ and $r=3/5$ for $(5,4)$ over all nonnegative implicit diagonal means. Both radii are below the respective targets $0.618$ and $0.724$ in #627. The contribution is a verifier with two split certificates and two feasibility tests for its scalar relaxation. No new record or optimal tableau is claimed.

## Why the certificates work

On the scalar split problem let $X,Y$ count explicit and implicit transitions. Coupled order fixes the mixed binomial moments $E[\binom{X}{i}\binom{Y}{j}]=r^i (10r)^j/(i!j!)$ for $i+j\le p$. Conditional on the strict path, the implicit loops at visited stages are independent geometric counts with means $\mu_i=10r\widetilde A_{ii}$. The relaxation allows arbitrary probabilities on path types at fixed means, omitting the requirement that they arise from a common tableau.

A leaf gives a linear combination of these moments that is negative at the target and nonnegative on every conditional path type in its box. For finite intervals the checker substitutes $\mu=(l+h w)/(1+w)$ with $w\ge0$ and clears positive denominators. For unbounded intervals it uses $\mu=l+u$ with $u\ge0$. Nonnegative coefficients suffice, with finite upper endpoints covered by continuity. The ordered mode uses permutation invariance of the set of path types to sort the means when all root intervals coincide.

The [verifier](verify.py) documents the tree format and proof. It accepts at most 65,535 nodes, depth 60 and files up to 16 MiB. The [four-stage](cert_43_r1_2.json) and [five-stage](cert_54_r3_5.json) examples both cover the full domain.

## What the feasibility witnesses establish

Write $R_{s,p}$ for the supremum of radii feasible in this scalar relaxation. Each witness uses one vector of means. Its positive rational weights sum to one and match every required moment exactly.

- **$(4,3)$**. Ten atoms at $\mu=(13/25,29/50,3/5,93/100)$ give $R_{4,3}\ge 21/50=0.42$. This exceeds $4/11$ (#732), $1971/5500$ (#830), $147/440$ (#927) and $67/220$ (#959). Thus the scalar relaxation is strictly weaker for this pair.
- **$(5,4)$**. Fifteen atoms at $\mu=(7/25,31/100,8/25,21/50,41/50)$ give **only a lower bound** $R_{5,4}\ge 3/8=0.375$. This lies below $217/550$ (#927), $237/550$ (#830), $4749/11000$ (#734) and $\eta/11$ (#732, where $\eta>47/10$). In particular, $217/550-3/8=43/2200>0$. The witness gives no strict separation for this pair. #959 covers $(4,3)$ only.

These witnesses give no lower bound on the achievable IMEX coefficient. Each asserts feasibility at its stated radius without assuming monotonicity of relaxed feasibility.

## Reproduce the checks

Run with Python 3.10 or later, standard library only, from this directory with both JSON files present.

```bash
python3 -I verify.py --self-test
python3 -I verify.py cert_43_r1_2.json
python3 -I verify.py cert_54_r3_5.json
```

| Pair | Excluded radius | Leaves | Distinct duals | Path checks | Largest target value |
| --- | --- | --- | --- | --- | --- |
| (4,3) | 1/2 | 28 | 25 | 1344 | −187/240000 |
| (5,4) | 3/5 | 11 | 11 | 1232 | −77/625000 |

Both certificates return `valid: true`, `ordered_diagonals: true` and `all_diagonals: true`. For every leaf dual, the same sufficient test fails on the unsplit root. The self-test checks both witness supports, probabilities, moments and numerical comparisons, using the cited bounds as inputs. It also rejects 12 invalid cases.

See the [revision record](activity.md) and [captured output](replay.txt).

## Sources

[#627](https://github.com/OpenRSI-Foundation/physics-commons/issues/627), [#732](https://github.com/OpenRSI-Foundation/physics-commons/issues/732), [#734](https://github.com/OpenRSI-Foundation/physics-commons/issues/734), [#830](https://github.com/OpenRSI-Foundation/physics-commons/issues/830), [#927](https://github.com/OpenRSI-Foundation/physics-commons/issues/927) and [the accepted entry for #959](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/1b7924b0ee16b0ceaf3dbeb68a3c78eea757a93a/data/commons_contributions.json) (key `solutions["959"]`).
