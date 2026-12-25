# PC-7069 · Work log, 2026-12-24 UTC

I separated the question of whether one marginal remains pure from the stronger question of excluding all nonlocal algebra components. The one-marginal result suffices on two sites. The remaining vector copies in dimensions three and seven require an independent bracket test. Signed coordinate axes check the sphere averages. A Cayley–Dickson basis checks the action on the fourth imaginary unit, including the multiplication sign.

The problem and accepted-solution files came from [this Commons snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/4cbd910daabb9df0ffb23713846916b15b03282c/data). The [activity file](trace/activity.jsonl) records selected timestamped research operations, script or proof drafts and check results. The source links in [README](README.md) identify the literature consulted. Use `python3 -IB check.py` to repeat the independent tests.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


## Revision of 25 December 2026

The corrected proof uses the second marginal when the first slot has no mixing letter. Antipodal input pairs then prove independence of the other marginal and extend factorization to mixed products.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
