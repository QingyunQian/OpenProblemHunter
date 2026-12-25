# PC-5594 · Research record

I used a missing transition between the ends of a three-layer cascade. The time average never reaches that transition. Independent rotations modulate the input and the intermediate overlap in quadrature. A full matrix calculation checks the order and sign of the resulting commutator.

The statement comes from the [official collection](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/1ebe73d30a6e7da85162a73d44147a35c9826c00/data). Research and writing used Codex. [Selected UTC records](trace/activity.jsonl) include research actions, drafts and checks where applicable. The session includes other problems.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


## Revision of 25 December 2026

The new calculation gives a family of negative third-order rates and isolates the drive orientation. It also tests when the leading coefficient vanishes.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
