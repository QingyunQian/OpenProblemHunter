# PC-9973 · Generating all bipartite PPT-entangled states

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Problem in the reviewed addition](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/498.json) · [Full proof and parameter instructions](proof.md) · [Research record](log.md) · [Timed excerpts](trace/README.md)

The finite construction applies in all requested local dimensions. A pair of supports determines an extreme PPT atom by an injective linear system. Two positive kernel forms at a reference atom have a fixed-size polynomial certificate. These forms determine crossing points between atoms. Free squared weights on the indicated atoms and crossing points give PPT-entangled states. The proof of coverage includes the singular boundary.

For an audit of the constructive requirement, start with §3 for the polynomial data and §4 for the forward map. The separation argument in §5 is only for surjectivity. There is no evaluation of separability on the output. The polynomial data can be large and recovering them efficiently is outside the claim.

## Reproducing the concrete two-qutrit example

Run with Python 3.12, standard library only and assertions enabled.

~~~sh
python3 -IB check.py
~~~

Compare with [check_output.txt](check_output.txt). The example in §7 uses a determinant bound for its kernel form. The script checks both the rational support equations and an independent modular rank certificate. It checks trace, partial transpose, ranks and scores on the six rank examples. The general coverage theorem is analytic and does not depend on this example.

The [proof](proof.md) links the prior extremality criterion, canonical witness form, gradient-ideal background and Tiles construction. Text and data CC BY 4.0. Code Apache-2.0. AI-assisted work using OpenAI Codex.
