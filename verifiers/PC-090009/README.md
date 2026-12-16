# PC-90009 · All-length Lyapunov certificates and exact end response for mixed dispersive channels

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90009) · Minimum directional amplification in stable multiband non-Hermitian chains with a prescribed bulk singular-value gap

## Scope

For supplied 2–8 mode orthogonally mixed models with J=1, checks the hopping budget, continuous Bloch gap, winding +1, stability for every open length, exact opposite-end gain G_L at a supplied L, and strict α < a₁(q,s). The three-dispersive-channel example has q=1/2, s=1/4, G₂=340/67 and 0.5538940286 ≤ exp(−α) ≤ 0.5538940287. This is a sufficient verifier for a structured counterexample family, with no global optimality claim.

## Verification argument

Read rational hopping scales, channel weights, onsite losses, an orthogonal left mixing matrix, a rational root bracket, a gain claim and piecewise quadratic Lyapunov forms. A spatial similarity and sine transform reduce all open spectra to one energy interval. Check affine Hermitian inequalities by exact Schur complements at each subinterval's endpoints. Evaluate cofactors in the physical basis, isolate the growing channel by its ellipse winding, and compare positive polynomial roots using rational arithmetic. No finite-size extrapolation or discretized momentum checks.

See [verify.py](verify.py) for the precise input class, acceptance test and implementation. A rejection may indicate an invalid witness, an inconclusive bound, or data outside the supported class.

## Reproduce

Use Python 3.12 without external packages. Run the commands from this directory.

```sh
python3 -I verify.py --self-test
python3 -I verify.py --example > sample.json
python3 -I verify.py sample.json
```

Positive cases include three dispersive channels, a two-mode active/flat pair, one and two stability intervals, G₂=340/67 and G₃=1445/118. Two semidefinite pivot controls and 15 rejection cases cover missing energies, bad metric, false stability margin, incorrect gap, winding, response, hopping, root or scalar comparison, and malformed input. Both ordinary and optimized Python tested.

The supplied [example](example.json) and [test output](check_output.txt) include a replay in a clean directory. The last three tests provide an empty object, truncated JSON, and an unexpected field in the example. The [development record](trace.txt) contains selected dated actions and outputs.

## Context and references

The two-mode output rotation and strict comparison are due to #309. The later bounds and sharp results are discussed in #391, #625 and #652. This proposal adds a reusable exact checker for candidate multichannel witnesses with multiple dispersive bands and user-supplied piecewise Lyapunov certificates. It does not claim priority for the counterexample or check the sharp unrestricted bound.

- https://github.com/OpenRSI-Foundation/physics-commons/issues/298
- https://github.com/OpenRSI-Foundation/physics-commons/issues/309
- https://github.com/OpenRSI-Foundation/physics-commons/issues/391
- https://github.com/OpenRSI-Foundation/physics-commons/issues/625
- https://github.com/OpenRSI-Foundation/physics-commons/issues/652
- https://github.com/DTitovAI/physics-commons-research/blob/aa322159de3034f6354176bb27b575005a9bfbfd/pc-90009/proof.md

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with implementation, mathematical analysis, testing and writing. Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
