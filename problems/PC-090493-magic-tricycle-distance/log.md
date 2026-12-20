# Development record for PC-90493

20 December 2026, UTC. The linked [event excerpts](trace/events.jsonl) preserve selected invocations, output lines and failures. Times for grouped entries denote a run or its start. Private paths, account information and host details have been removed. These are selected records from a longer joint session, not a complete chat export.

| Time | Work and checks |
| --- | --- |
| 14:39–14:48 | Read the official entry and proposal, searched prior results, reconstructed regular representations and verified ranks. Examined block projections and low weights. Built X and Z syndrome inputs with logical labels. |
| 14:48–14:53 | An incidence assertion caught a mix-up between stabilizer row weight and column degree. Corrected both the check and the loops. A first serial run found a Z word at 14. Restricting X to an empty first block recovered a weight-40 layer. QArena describes this same construction. |
| 14:54–14:58 | Tested row choices, then extra slack on the odd rows and capacity transfers on even rows. Used the weighted-check approach in QEDist. The first prototypes were for development only. |
| 14:59–15:08 | Started an initial split search. Wrote a separate direct-reduction traversal with state copies. Translated the Z support by (1,0,0) to obtain the odd intersection. Checked both supports with the [proposal verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/dcf4bad8f1a870f60fb0210c907cdaa600327dc1/proposals/exact-x-distance-magic-tricycle-480-15-code/verify.py). |
| 15:08 | The first split failed the consistency test. A return on an empty neighborhood could leave scratch degrees from preceding rows nonzero, changing subsequent branching. Discarded that run in full. Empty neighborhoods are now detected in a separate pass before touching the shared counters. Sorted the active list through the split depth and required equality of every exported prefix list to the fresh serial one. |
| 15:09 onward | Rebuilt the primary search and reran all shards. Tested with address and undefined-behavior sanitizers on Z through 12, X through 22 and the X prefix generator. Compared the selected sets and syndromes for all 8,939 jobs against the other implementation. Recovered both upper weights as controls. |
| 15:11 onward | The separate state-copy search finished with no logical through the two caps. Checked the full corrected partition, recorded the depth counts, and repeated the smaller controls in a fresh directory. |

Both implementations use the same mathematical pruning inequalities. They differ in how they generate checks, represent the partial support, test membership, order active checks at depth and distribute work. The full outputs are in [check_output.txt](check_output.txt).
