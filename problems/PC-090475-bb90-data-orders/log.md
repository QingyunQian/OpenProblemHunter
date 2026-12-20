# Selected activity record

Times are UTC on 19 December 2026. These entries describe observed research activities and outputs within this session. They are a curated record rather than a transcript. No private prompts, credentials or machine identifiers are required.

| UTC | Activity and result |
| --- | --- |
| 16:18–16:19 | Read proposal #3708 and its matrix convention. Tested syndrome-guided search from the two inequivalent data blocks. Found 70 and 54 anchored supports and 558 distinct translates of weight ten. |
| 16:20 | Checked all 15 pairs of a reference X check. A graph test gave cyclic components but did not enforce the chronological order of opposite interactions. This test was dropped. |
| 16:23 | Enumerated possible repair sites on an opposite check for the logicals containing each ordered pair. |
| 16:28–16:30 | Compared the board's uniform and nonuniform scope and evaluated the first repair test. An early uniform enumerator allowed repeated Z-ancilla slots across the two blocks. Requiring all six slots distinct recovered the reference 8,496. |
| 16:31 | The first two tests left 80 uniform cases. Inspected the earlier opposite interactions that prevented an immediate repair. |
| 16:32–16:34 | Matched gate histograms on check and data wires by linear programming. Only six time profiles on either side survived. Checked the extremal and second gates. |
| 16:36–16:40 | Tried unrestricted Boolean models. A dual calculation supplied the integer table after multiplication by six. |
| 16:44–16:47 | An exploratory model produced a spurious contradiction from an incorrect reversed implication. A later compact variant also initially required both blocks to have degree one in both directions. Discarded those runs. Corrected the sign and restricted the two-block requirement to the appropriate pattern. Used a pinned surviving uniform example as a satisfiable control before adding the second repair. |
| 16:50–16:54 | Identified variables along prime-order translations. Generated and replayed five proofs for the model retaining gate times. |
| 16:57–16:59 | Replaced the LP step with integer enumeration. Independently checked both logical families and replayed six cycles for all uniform schedules, including the last 80. |
| 16:59–17:01 | Removed layer variables, keeping data orders and independent per-check choices. All five reduced formulas were inconsistent. Checked each derivation by positive-hint reverse unit propagation. |
| 17:03 | The unrestricted timing search reached 620 seconds with no decision. Its timeout is excluded from the proof. Compared all release CNFs against the certified inputs byte for byte. |
| 17:04 onward | Started a second-host reproduction in a fresh directory. Also evaluated the clause predicates at independently enumerated representative wire orders. See the verification log for outcomes. |

## 20 December 2026, UTC

The proposal was assigned PC-90475. A further attempt with an anchored check in the unrestricted search timed out, so we kept the theorem restricted to actual symmetries of the data orders. At 14:52 we started a fresh replay using Python 3.12.3 and CaDiCaL 2.1.2. At 15:01 we compared hashes for all five inputs and five LRAT files with the original verification record. All ten matched. Removing the last line from the proof for shift 9 caused rejection. See [tool excerpts](trace/events.jsonl) and [recorded outcomes](verification.txt).
