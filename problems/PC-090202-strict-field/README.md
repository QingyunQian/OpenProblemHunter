# Fixed fields and angular resampling for the XY gauge glass

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

Partial result on [PC-90202](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90202) · [Proposal #1992](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992)

**What is proved.** For the full squared overlap with a strictly uniform field, the annealed expectation is $O(1/N)$ under either sufficient condition in the corresponding row.

| dimension | every fixed positive field | every finite positive inverse temperature |
|---|---|---|
| 3 | $0<\beta\le0.428104$ | $h\ge12$ |
| 4 | $0<\beta\le0.296008$ | $h\ge16$ |

[Fixed-field estimates](bounds.md) give the single-spin transport argument, including the endpoints in the right column, the comparison with the untwisted ferromagnet, an elementary path bound and a stronger finite certificate.

[Resampling alternative](alternative.md) covers all fixed positive $\beta,h$ in dimensions three and four. With an added probe of size $t$, the part of the total free energy odd under probe reversal has variance $o(N)$ over independent gauge angles as $t\to0$ and $L\to\infty$, uniformly at fixed transformed bonds. The proof keeps distant angles when projecting onto a cube. If the full overlap survives, single-site variations of this odd part must remain sensitive in mean square to arbitrarily sparse angle resampling. The proof recovers the complete single-spin vector from a centered angular log curve, including its radial component.

**Open point.** The alternative does not rule out contributions whose Fourier supports grow with the volume. We do not establish the unrestricted limit.

## Reproduction

Run [check.py](check.py) with Python 3.8 or later using only the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS check.py
~~~

[Output](output.txt) gives exact rational transfer bounds and a discrete control of conditional projection, variance decomposition and resampling. The finite path calculation certifies the larger inverse-temperature intervals. The discrete control checks the algebra on a test function. The general theorems require mathematical review.

[Work log](log.md) · [Redacted research and tool records](trace/README.md)

## Sources and scope

The original question concerns uniform fields in the setting of [Okuyama, Ohzeki and Nishimori](https://arxiv.org/abs/2611.14109). The [materials by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy) supply the gauge reduction, angular twist and four-dimensional variance argument. We adapt those estimates and specify the dependencies in the two proofs. The transport comparison, doubled-spin comparison, path count and elementary Fourier arguments are given directly. No assertion of priority is made for general high-temperature or strong-field uniqueness techniques.

OpenAI Codex assisted with research, derivation, verification and writing. Text and data are licensed CC BY 4.0. Original code is licensed Apache-2.0.

[Timestamped session excerpts](trace/session.jsonl) · [Provenance and reading guide](trace/README.md)
