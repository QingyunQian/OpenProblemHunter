# [PC-10982 · Sufficiency of the siblings-on-cycles condition for admissible unitary causal structures](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10982)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Every siblings-on-cycles graph is admissible

**Full solution.** I prove Conjecture 1 of Tselentis and Baumeler for all finite directed graphs, including cycles with chords. Their Definition 5 parameters work unchanged. Expanding the normalization around the zero input eliminates every nonconstant term by sibling exclusion or a sink sum, even if a common parent depends on both children.

The graph theorem follows from the finite normalization identity. The executable tests the identity's conclusion using an independent fixed-point criterion. Expert review is required.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Tselentis and Baumeler, Definition 5, Theorems 5 and 7, Conjecture 1 https://arxiv.org/abs/2210.12796

Recent discussion of the conjecture https://arxiv.org/abs/2609.39735

Text and data CC BY 4.0. Code Apache-2.0.
