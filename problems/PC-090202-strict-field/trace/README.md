# PC-90202 · Fixed-field bounds and the qualitative alternative

[Machine-readable events](session.jsonl) · [Proof and reproduction](../README.md)

Successive fragments with the same file name are in write order. The exploratory floating-point thresholds precede the certified rational endpoints. The resampling statements in this record concern the qualitative argument in #2276. The later quantitative work in #2286 has separate evidence.

The JSON lines are a scoped export of the original Codex work, ordered by UTC. File content is taken from the original tool inputs. Commands are shortened to the scientific invocation, with machine-specific wrappers removed. Output times are the times of the corresponding tool returns. The progress excerpts retain the original Chinese and add an English translation. Unrelated work, personal information, private messages and orchestration are excluded. The export covers recorded events and does not fill gaps between them. Any later annotations are outside the historical events.

## Earlier Redacted execution excerpts

UTC on 17 December 2026. These are selected tool events, with private locations, machine names and unrelated activity omitted. See [work log](../log.md) for the development and limitations of the argument.

| Time | Operation | Observation |
|---|---|---|
| 08:25–08:27 | Official index and GitHub search across issue states, then read [#1992](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992) and pinned files | Assignment in the proposal thread. Only the proposal matched the exact identifier. |
| 08:30–08:31 | Literature search on XY comparisons, currents, field strength and transport | Kept the proof self-contained and separated fixed-field estimates from the resampling alternative. |
| 08:36 | Python and SciPy estimate of elementary path thresholds | Approximately 0.4129174 and 0.2904194. Used only for orientation. |
| 08:36 | Enumerated walks with seven directions retained, estimated endpoints | 1832 and 3287 states. Chose nearby lower rational endpoints for verification. |
| 08:36:50–08:36:51 | Standard library integer and rational verification | [Output](../output.txt). |
| 08:37:13–08:37:14 | Independent host, same code with isolated Python and comparison of outputs | Byte-for-byte match. |

~~~text
python3 -IS check.py
dimension 3 states 1832 max ratio 1093763385344259742399/228918015351950683131
minimum weight 457836030703901366262 maximum weight 1279347563630739277465
beta 53513/125000 margin times 1e9 (floor) 2106
dimension 4 states 3287 max ratio 24211796103439068027828497/3544768139050129247409323
minimum weight 42537217668601550968911876 maximum weight 78645688594791114317006509
beta 37001/125000 margin times 1e9 (floor) 2482
exterior masks, conditional variance and refresh identity: 3182/9
PASS
~~~
