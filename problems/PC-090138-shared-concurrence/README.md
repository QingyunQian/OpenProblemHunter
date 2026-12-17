# PC-90138 · Cross-cut concurrence at fixed purity

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

This directory collects both parts of [submission #2011](https://github.com/OpenRSI-Foundation/physics-commons/issues/2011) on [problem #1730](https://github.com/OpenRSI-Foundation/physics-commons/issues/1730). The proof files and numerical controls are unchanged from the two original submissions of materials. The arbitrary overlapping case remains open.

| Claim | Argument | Controls |
|---|---|---|
| All cross pairs under a block-diagonal marginal hypothesis | [Marginal proof](proof.md) | [Program](verify.py) and [expected output](checks.txt) |
| One arbitrary star and a vertex-disjoint matching, with no marginal hypothesis | [Statement](stars/stars.md#theorem) and [proof](stars/stars.md#proof) | [Rational examples](stars/verify_stars.py) and [output](stars/stars.txt) |
| Multiple stars under the stated extra witness condition | [Witness requirement](stars/stars.md#witness-requirement) and [proof](stars/stars.md#proof) | The six-qubit example uses two stars |
| Necessary three-edge path on four distinct vertices in any five-qubit violation | [Five-qubit consequence directly below the theorem](stars/stars.md#theorem) | The five-qubit example checks the one-star-plus-matching pattern |

## Reproduction

Run in this directory with Python 3.10 or later and NumPy. Keep assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify.py
python3 -BIS stars/verify_stars.py
~~~

The first program includes a rational test and numerical controls. The second checks every cross pair of the two example states with rational arithmetic. The graph implication follows from the analytic argument. A three-edge path alone does not imply a violation.

## Provenance

The original [marginal package](https://github.com/QingyunQian/OpenProblemHunter/tree/2f7860aa475852e9f0a186c314b5820e3050e943/problems/PC-090138-shared-concurrence) and [star supplement](https://github.com/QingyunQian/OpenProblemHunter/tree/c8775906db5da6231a2f26185b59738cb198cfc3/problems/commons-dec17/PC-90138) were previously linked in different fields. Selected timestamped records and logs accompany [part one](trace.jsonl) ([log](log.md)) and [part two](stars/trace.jsonl) ([log](stars/log.md)). These are excerpts. Text and data CC BY 4.0. Original code Apache-2.0.
