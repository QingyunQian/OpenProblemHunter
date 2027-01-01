# Research session excerpts for PC-11855

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I designed heading-dependent tumbles to preserve a conditioned run law and derived the capacity and neighboring exchange current. The finite enumeration checks the microscopic dynamics.

## Earlier working manuscript

## Facets of a conserved gap process
Treat vacancy strings between moving particles as masses. A departure law depending on a gap can generate a selected finite peak and a finite capacity of the gap fluid. Above capacity a macroscopic gap coexists with the same fluid. Construct an exclusion process with a second control acting on the dense strings, and track the exchange sign.

## Recorded events in the coordinating session

**2027-01-01 03:46:27 UTC** · Problem and sources

    Read PC-011855 at 5c795f2e236fc41bb236cfcb3a3c7171706d84ae · data/commons/p/592.json. Microscopic control of microphase and bubbly phase selection

**2027-01-01 03:46:28 UTC** · Earlier submissions

    Checked Physics Commons open and closed issues for PC-11855 and PC-011855. Search hits by issue number: 11855, 13716.

**2027-01-01 03:47:29 UTC** · Literature and priority check

    motility induced separation active exclusion process gaps zero range condensation fluctuating speeds bubbly microphase general run tumble | Sources requested https://doi.org/10.1088/1361-6633/add278 https://arxiv.org/abs/2611.08296 https://arxiv.org/abs/2608.11184 | Document searches

**2027-01-01 03:48:21 UTC** · Working manuscript

    Saved preliminary definitions and a working result for comparison with the final theorem.

**2027-01-01 03:52:15 UTC** · Remote CPU check

    Ran gap_chain.py with Python 3. Output
    holes True theta 1/50 states 1120 max residual 0 capacity 163/542
    holes True theta 1/5 states 1120 max residual 0 capacity 163/92
    holes False theta 1/50 states 1120 max residual 0 capacity 163/542
    holes False theta 1/5 states 1120 max residual 0 capacity 163/92


**2027-01-01 03:53:00 UTC** · Manuscript review

    Checked the gap and occupied-run reverse rates separately. Exact rational balance is also verified for all 1120 states at each of the four test settings. The thermodynamic result uses the tail argument.

## Revision · 2027-01-01 06:00:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17765#issuecomment-8273396636)

Proved the heading-reversed path symmetry, including holding times, and separated the kinetic effect of tumbling from the stationary control parameter.

Stationary phase selection in two designed one-dimensional run-sensing particle systems. Persistence-driven selection in general active suspensions is unresolved.
