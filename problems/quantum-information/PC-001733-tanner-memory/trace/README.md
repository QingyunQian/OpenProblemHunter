# Selected AI-assisted research records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex with GPT-6 and GPT-6.3 Astra at xhigh assisted with the
literature audit, choice of construction, mathematical development,
software, execution, cross-checks and drafting. The records below are
selected artifacts dated 2026-12-27 UTC.

|Work|Artifacts|
|---|---|
|Generating rule and selection history|[Family](../tanner.md), [log](../log.md)|
|Seed and circuit|[Reconstruction](../verify_tanner128.py), [instance](../tanner128.json), [checks](../tanner128.txt)|
|Fixed paired protocol|[Protocol](../benchmark.md)|
|First comparison|[Backward](../memory.py), [forward](../forward.py), [pair results](../forward.txt)|
|Decoder sensitivity|[Second decoder](../pairs.py), [counts](../pairs.txt), [independent count](../pairs_forward.txt)|
|Bounds at higher noise|[Projection](../triples.py), [integer enumeration](../misses.cc), [output](../triples.txt)|
|Claim and scope|[Comparison](../comparison.md)|

The included verification scripts give finite checks. Asymptotic
membership also uses the cited mathematical results. No expert review
is claimed.
