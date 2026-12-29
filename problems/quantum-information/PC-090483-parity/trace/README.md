# Selected dated records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial record, 29 December 2026 UTC. Entries summarize research and verification outputs, with times from the session clock or command starts.

| Time | Milestone |
| --- | --- |
| 00:35–00:39 | Read the entropy comparison in #4330, the prior local deletion test and the newer depolarizing converse in #11537. The threshold itself remained open. |
| 00:39–00:44 | Considered one parity on repeated copies of a check direction. The two comparison statistics are the mean squared posterior sign and the affinity of the syndrome translate. |
| Around 00:45 | A sampled C++ search through length seven did not find a full-record separation for the tested depolarizing parameters. This was not exhaustive. |
| 00:46–00:48 | Binary scalar searches found an independent noise example at bit error 0.015 and phase bias 0.437. A coarser local comparison at weight 27 gave a small interval of separation for depolarization. |
| 00:50–00:53 | The all-X plus even-Z family allowed direct computation of the phase-parity correction. A scan of odd block sizes indicated a separation for length 39. |
| 00:53–00:57 | Rational log enclosures rejected 0.186700 for that length. The corrected 0.186693 passed together with the coarser comparison and independent noise example. |
| 00:57:17 | The certificate ran successfully. The subsequent output label distinguishes the one-copy expression from an exact loss when the records are coarsened. |
| 00:58–01:01 | The [proof](../proof.md) records disjoint local tests, bounded locality of the transformed code and the strict equality case. The [examples](../examples.md) distinguish the claims made for the three laws. |
| 01:03:13 | The [rational tests](../parity_check.txt) and [two-copy enumerations](../small.txt) passed on a remote CPU. |

These records do not include a formal proof assistant run or an exhaustive search for the transition.
