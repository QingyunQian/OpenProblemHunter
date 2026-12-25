# PC-90831 · The sharp mapped Padé pass count is 13 of 27 on the worse Hubbard cluster

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can one resummation rule take ten exact orders of the interaction series to the pair responses at U = 6t on two different eight-site Hubbard clusters?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90831)

**Partial result**. The exact optimum left open in [#7193](https://github.com/OpenRSI-Foundation/physics-commons/issues/7193), for the family in partial item 3 of #6839 on dev.json. A single type and parameter pair is shared across records, geometries and responses.

The maximum of the smaller of the two joint pass counts is exactly **13/27**. Type $`[0/10]`$ at $`s=-209/217`$, $`c=1755/896`$ attains 13 on each cluster. The sharp worse-cluster d-only maximum is **16/27**. On tilt d alone the maximum is **17/27**. A single interval certificate proves all three upper bounds over all 66 types and the entire parameter rectangle. All lower witnesses use rational arithmetic.

This completely resolves the three finite-data optimization questions. Existence of a transferable rule in the broader problem remains open. The result does not bound the outcomes of random draws or instance-dependent choices. The reproducible certificate uses Python 3.10+ and g++ with C++20 and signed 128-bit integer support. GCC 13 was used.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ and g++ 13) and compare with [output](output.txt). The checker proves the three sharp counts. The optional flags audit the [integer inputs](data.txt) and regenerate [the box certificate](cover.txt). [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
