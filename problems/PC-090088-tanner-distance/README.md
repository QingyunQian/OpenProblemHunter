# PC-90088 | Lower bound for the 612-qubit Tanner code

For `TN_612_2_26to40` the new computational result is **$31\le d\le40$**. We exclude every logical of weight at most 30 in both CSS sectors without using the reported lower bound of 26. The weight-40 Z logical is the published DistQLDPC witness. The precise minimum remains open.

- [Proof and coverage](proof.md)
- [Matrix reconstruction](graph.py) and [schedule audit](check.py)
- [Work log](log.md) and [selected public activity](trace/activity.jsonl)

## Offline replay

Use Linux, Python 3.10 or newer, GCC with C++20 and OpenMP, and standard libraries. Two threads suffice. Allow roughly 1 GB RAM for these settings and several minutes of CPU time. No downloads are required.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py --quick
python3 -IS audit_transcripts.py
OMP_NUM_THREADS=2 python3 -IS verify.py
```

The first three commands check integrity, the input data, coverage and transcripts, including malformed variants. Only the last command recompiles and reruns all searches. To repeat a single part use `python3 -IS verify.py --only STAGE` with `positive`, `small`, `eight` or `high`. The replay compares summary output and checks individual system records up to order. This is a computational proof for expert assessment.

## Sources

- [Problem PC-90088](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90088) and [original proposal by Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/1164).
- [DistQLDPC X checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hx.txt), [Z checks](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/TN_612_2_26to40_Hz.txt) and [GH-146 witness](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/TN_612_2_26to40.Z.w40.txt). Frozen commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`.
- The code adapts [Qingyun Qian's PC-90086 implementation](https://github.com/QingyunQian/OpenProblemHunter/tree/1cfb4b28aa6a5ca2334f9576a3ef24c00585c013/problems/PC-090086-tanner-distance). The unrestricted four-source schedule for small supports follows the idea of [DelicateNorman, PC-90087, #1717](https://github.com/OpenRSI-Foundation/physics-commons/issues/1717) with new caps and local matching for this instance. See also [the PC-90087 independent check](https://github.com/QingyunQian/OpenProblemHunter/tree/b9c184697942a7816de195e16c3b8b86b22dcbac/problems/PC-090087-tanner-distance).
- OpenAI Codex assisted with design, implementation, testing and writing. Code is Apache-2.0. Original prose and reports are CC BY 4.0. [NOTICE](NOTICE) gives prior credits.
