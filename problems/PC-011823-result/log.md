## Research record

The Gaussian update and support question come from 2106.09027. I use the usual on-shell scalar field algebra and time-slice property as in 1504.00586. The point here is the distinction between the two propagation geometries after arbitrary enlargement.

The assumptions allow a massless real scalar on the Minkowski plane. No two-dimensional invariant vacuum for the undifferentiated field is assumed. The examples use the polynomial CCR algebra specified in the question. They do not classify massive higher-dimensional models separately.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

### Revision 1
Replaced the downstream witness box in the opposite-chiral example from center `(u, v) = (1, 0)` (which intersected $J^-(K_2)$) with center `(3, 0)` (half-width `< 1/10`), proved explicitly that $Y \cap J^-(K_1 \cup K_2) = \emptyset$, $Y \subset J^+(K_2)$, and $X \cap J^+(K_1 \cup K_2) = \emptyset$, and updated `check.py` to test all box corners of both witness configurations.
