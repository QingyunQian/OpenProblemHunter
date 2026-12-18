# PC-9335 · Local-unitary orbits of four-party perfect tensors

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Statement in the reviewed addition](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/466.json) · [Proof and formulas](proof.md) · [Research record](log.md) · [Selected timed events](trace/README.md)

**General result.** For labelled parties of every common dimension $d\ge3$, §§1–4 of the proof give finite generating invariant coordinates and a basic closed real image described entirely in those coordinates. This follows the second classification format of the problem. Both the relation cutoff and the polynomial matrix imposing real realizability are specified. The general bounds are too large for a practical enumeration. The paper gives uniform index formulas, including the specializations to dimensions four and six.

**Concrete result.** Sections 5–7 classify the entire 16-phase family supported on the order-four field code under arbitrary local unitaries. Multiply the four phases on each unused parallel line. Two arrays represent equivalent states precisely when the four products agree up to a common phase and an even permutation. This is a small quotient with no genericity assumption on the phases. It is specific to the indicated support.

## Verification

The main classification is analytic. For the extra order-four result, run the following in this directory with Python 3.12 and the standard library, with assertions enabled.

~~~sh
python3 -IB check.py
~~~

Compare with [check_output.txt](check_output.txt). The checker verifies the four-copy expansion, the alternant, the affine permutation group and the two binary ranks from the hardcoded diagrams. The checks use integer arithmetic. They do not try to list the general invariant ring. The [discovery program](trace/discovery.py) is optional and uses a separate field elimination to find the witnesses.

**Prior context.** [Rather et al.](https://arxiv.org/abs/2212.06737) give the comparison criterion and explicit inequivalent classes. [Pandya](https://arxiv.org/abs/2610.16673) studies real six-level solutions on particular supports. The general construction uses [Derksen's bounds](https://bpb-us-e1.wpmucdn.com/sites.northeastern.edu/dist/7/497/files/2020/12/A.I.a.7.pdf) and the [Procesi–Schwarz real orbit-space theorem](https://www.math.ru.nl/~bosma/pubs/rwca04.pdf#page=105). The proof gives the hypotheses and the application of each theorem.

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted work using OpenAI Codex.
