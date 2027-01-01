# Research session excerpts for PC-91658

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The pure-state and large-floor results serve as comparison points. A weighted identity treats small perturbations and the terminal zero leaves absorb the Taylor remainder. A second argument uses equality at return and a continuation outside the return cone to handle policies with moment exponents approaching zero.

## Contributing session

2027-01-01 00:37:57 UTC | Rechecked the expert card and both number formats in the issue tracker. Titov #16775 covers the pure case and large floors. For the unresolved mixed regime, the target here is a uniform neighbourhood of the entire collinear family, including independent direction choices after a return to zero. Derivative comparison at positive lattice points can be expressed by a positive nearest-neighbour walk biased by its radius. The zero-radius branch needs a separate curvature estimate.
2027-01-01 00:38:31 UTC | A finite-floor local comparison alone need not remain valid as the floor goes to zero. The intended uniform argument now separates a compact band of Gaussian parameters from its tail. On the compact band, the curvature at zero is controlled by a nonnegative Fourier integrand for even remaining length. In the tail, discard the favourable terminal loss at lattice zero and use exact propagation of the tangent terms on the nonzero lattice. This avoids any inverse-floor constants.
2027-01-01 00:38:49 UTC | Global small-floor consequence. A putative improving sequence with coherence tending to one has a convergent policy subsequence. At an interior limiting Chernoff parameter, equality in the pure Laplace comparison forces equality of fourth moments. At the zero parameter, equality of the return probability forces straight choices only inside the return cone. Outside that cone the policy can be replaced in advance by straight continuation using ordinary concavity of the small-floor payoff. Both cases therefore enter the same uniform neighbourhood.
2027-01-01 00:39:37 UTC | Changed the proof strategy after checking consecutive visits to zero. A quadratic replacement at a zero child also affects the comparison at its positive parent, so the compact Gaussian band argument would require an additional curvature induction. Instead follow a prescribed excursion from each zero node to a terminal zero with no intermediate returns. Away from zero the propagation error in radius is linear in the angular deficit. This bounds every terminal nonzero error by O(D+Z), with D the total angular deficit on positive nodes and Z the largest terminal return radius. At small floors the gain at a zero leaf absorbs the O(Z^2) remainders. This route targets the global high-coherence theorem directly.
2027-01-01 00:40:59 UTC | First proof completed. The exact weighted squared-radius identity gives a positive linear term in D. The largest missed terminal return Z yields a lower payoff correction of at least 2^(-N)((a+Z^2)^(-1/2)−2)Z^2. These two terms handle the Taylor losses. The global step uses #16775 §§1–3 for the pure inequalities, with separate equality arguments at interior powers and at the zero-power limit.
2027-01-01 00:40:59 UTC | Revision after checking the zero and exterior cases. Added the explicit positive residual b_N D/2, justified positivity out to the kernel edge, and stated why the straight replacement is valid throughout each selected subtree. The result supplies an interval depending on the size. No global all-coherence assertion is made.

## Recorded events in the coordinating session

**2027-01-01 00:41:15 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/4582.json and the proposed manuscript.

**2027-01-01 00:41:16 UTC** · Prior submissions

    GitHub issue search in all states for PC-91658 and PC-091658. Results by number: 16775, 16485.

**2027-01-01 00:41:16 UTC** · Literature search

    mixed coherent control high coherence even N quantum weighted radius zero leaf Titov equality sharp bound chain

**2027-01-01 00:45:17 UTC** · Manuscript review

    The directional tree is compact after ordering the two children. Slopes at indices two apart are separated on the finite tree. Expanding the two child squares gives exactly the nonnegative difference in (4). Connectivity to a terminal reference zero controls positive terminal deviations. I checked the small-radius parity cases of the return induction and the domain of the concave continuation at first exit. The Laplace comparison and large-exponent estimate are inputs from Titov, sections 2 and 3.
