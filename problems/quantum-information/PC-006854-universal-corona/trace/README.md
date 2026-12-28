# Selected dated records

All times are UTC on 2026-12-28. The following is a partial record of the mathematical drafts and check runs, with minute precision for draft observations. It is not a full session export.

|Time|Work product or observation|
|---|---|
|12:48–12:53|Considered the holographic extension of [Shi's register](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041). The design used a Steane excursion through seven good inner codes, a moving occupied interval and two alternating matchings. The initial design with preallocated auxiliary slots left the status of the new input unclear.|
|12:52–12:57|Checked the live problem, [prior solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/7881), its [layer wiring](https://github.com/DTitovAI/physics-commons-research/blob/e7a39ef3c61e9cd3c14d0201ab99acb590c97869/pc-6854-nested-stabilizer/proof.md#4-a-single-tiling-for-every-cut) and related public work. The gate question was the unresolved part.|
|13:00|First complete construction used the normalized contraction $\sqrt{2}\sum_x\langle x|_L\langle x|_R$ with an encoded Bell state. The draft sharpened the inner distance and the matching bound.|
|13:01|A separate replacement for §5 used the coherent Bell basis change and two arcs that terminate at the unique common site of $P,Q$.|
|13:04|Merged the deterministic layer into the [proof](../proof.md). Every previous layer stays fixed and the whole new layer is isometric on its incoming space.|
|13:08:11–13:08:14|Remote CPU run of the exact examples and the wrong-order control. [Source](../verify.py) and [output](../verified.txt) accompany the submission.|

SHA-256 identifiers from the run follow.

    11386e2c2da38ad99e2a4cc740f2ada4b386d0b4ee276216c21dce5c66bdf5e5  verify.py
    c6f6eed36950045b72b5e1b4dd44ef36fef3f5078d76d150fc82090f7d64f03e  verified.txt

The [work log](../log.md) explains the changes between the drafts. The proposed result uses the per-generator convention and permits the register and the length of a compiled word to grow.
