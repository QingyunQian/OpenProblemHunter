# Selected records from 2026-12-28

UTC. Draft times are approximate file times, and test times come from remote execution. This is a partial retrospective record of artifacts and checks. See [the work log](../log.md) for the intermediate results.

|Time|Event|
|---|---|
|12:20–12:29|Incidence drafts reached a pair-table bound of 27. The path draft treated parallel bundles and the unit available at a $(2,1,0)$ site.|
|12:31–12:35|Revised counts gave general incidence 18 and CSS incidence 15. The [independent presentation](../example311.md) and its [finite example script](../sample311.py) were recorded.|
|12:35–12:45|Refined the CSS count by partitions, then by a [separate equality-case argument](../css11.md). Added the simultaneous deletion proof to [the incidence argument](../incidence.md).|
|13:01:31–13:01:36|Reran the [incidence tests](../check_incidence.py) and the eight examples. The [incidence output](../incidence_test.txt) includes 90 local tables. The [example output](../sample311.txt) matches the first run, through 4,804 physical qubits.|
|13:07–13:15|Wrote the [chain proof](../seams.md) for type $(3,2,0)$ and [the extension to repeated visits](../revisits.md). The [CSS consequence](../css-inclusion.md) allows unbounded auxiliary multiplicity.|
|13:25:33–13:25:34|Checked the [integer accounting](../counts.py), including 36 remaining junction budgets. [Output](../counts.txt).|

The three check scripts use only the Python standard library. The search for small incidence tables is a check of necessary inequalities. Realizability of every surviving table is not assumed.
