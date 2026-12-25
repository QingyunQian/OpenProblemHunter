## Research record

Campbell and Browne (0908.0836, especially the strict-interior argument after Lemma 2, and 0908.0838) supply the state-reduction theorem. I use it on conditional slices of a Choi contraction. The flag rigidity argument and uniform unnormalized gap extend the state statement to an open channel neighborhood, not merely a measure-and-prepare line.

The radius is sufficient and conservative. The assertion is pointwise in finite query count and does not assert an open set working for unbounded counts.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.


## Revision of 25 December 2026

The supplement derives the rigidity of tying branches and increases the guaranteed normalized Choi trace-norm radius by a factor of $`4^n`$.

See the [supplement](revision.md) and [session excerpts with UTC anchors](trace/session.md). Run `python3 -IB revision_check.py` in this directory and compare with [revision_output.txt](revision_output.txt). The additional tests cover explicit cases.
