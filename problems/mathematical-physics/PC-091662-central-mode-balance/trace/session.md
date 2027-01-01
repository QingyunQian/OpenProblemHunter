# Research session excerpts for PC-91662

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The cone upper bound alone loses the relative heights of the two signs. Recovering these heights requires the equation at the almost touching balls. The finite-p test rules out a large slope jump and bounds the central profile on shrinking spatial scales.

## Earlier working manuscript

### Finite-p comparison lemma

Let the larger peak be one, smaller peak $B$, and measure distances in units of the optimal inradius. Near the center use coordinates $(t,y)$ pointing along and perpendicular to the peak pair. An additive error $e$ in both normalized slope estimates gives
$$u\ge\max(q,Bq),\quad q=t-Cy^2-e.$$
The inequality on the negative side uses distance to the whole positive ball. The center has value at most $O(e)$ by reversing the roles. If $\delta=1-B$ is large compared with $\sqrt e$, touch from below by a quadratic with slope $(1+B)/2$ in a box of width proportional to $\delta$. The boundary separation is of order $\delta^2$. Strict positive second derivative in the gradient direction contradicts the mode equation at contact.

## Recorded events in the coordinating session

**2027-01-01 00:03:21 UTC** · Literature and problem review

    Kawohl conjecture on nodal lines of second modes in the square. Look for any known rigidity for straight chords or localization for large p.

**2027-01-01 00:05:45 UTC** · Earlier result and proof milestone

    Compared issue #17062 and its proof. It classifies straight chords and resolves the small-p limiting partition. For large p the two inscribed cones localize the peaks, but do not fix their relative heights. A barrier at the almost-tangency gives a comparison even before passing to the limit.

**2027-01-01 00:07:14 UTC** · Manuscript review

    A two-leg path averaged at radius d/p gives an additive error of order (log p)/p for each sign normalized separately. Near saturation of the two Cartesian separation bounds puts every pair near opposite corners of the inner square. To recover relative normalization, a lower quadratic test in a box of width proportional to the slope jump leaves a quadratic gap on its boundary and has a strictly positive longitudinal second derivative. The polynomial upper bound for the scaled eigenvalue cannot offset the exponentially small source at contact. Both strict signs used for crossings come from the inner balls.
