# Square-root distance for weight-four CSS checks with arbitrary branching

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial solution of [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155). Assume $k>0$, qubits, and a commuting generating list of stabilizers of weight at most four. Counts refer to the given list. The constants below are absolute.

* **CSS.** Write $h$ for the number of sites where both X and Z incidences are at least three. Then $d^2=O(n(1+h))$. In particular, $d=O(\sqrt n)$ if the smaller incidence at each site is at most two. The smaller type can vary from site to site. The other incidence can be arbitrarily large. This includes every CSS list of total incidence at most five.
* **General Pauli.** Count a site once in $e$ if it uses all three nonidentity labels, or if at least two labels each occur at least three times. Then $d^2=O(n(1+e))$. This includes the same square-root result for lists using at most two labels per site with minority multiplicity at most two, after local changes of axes.
* **Scope.** A family with $d/\sqrt n\to\infty$ would require an unbounded number of exceptions in every presentation. The estimate still allows this. In particular it leaves unrestricted CSS $(3,3)$ sites and general $(2,2,1)$ sites open. The earlier separate bound for $(3,1,1)$ patterns can be better on some lists.

## Reading the proof

1. [Choose a minimum-weight basis](normalization.md). This controls both incidences and certain pairs that could otherwise give false cycle counts.
2. [Prove the local estimate](motion.md). For a connected part of the heavy-edge graph with $b$ boundary edges, all but $O(1+b)$ sites have local X syndromes expressible using low sites. A score lower bound gives twelve units per independent cycle up to boundary and constant terms. The positive components use at most eight per independent cycle. The difference bounds all remaining losses, even with unbounded branching.
3. [Delete the pivot forest and control the lift](layers.md). Each boundary edge is paid for in only one layer. The resulting one-sided costs have total $O(n)$. A separate argument handles logicals on bounded sets. Closed components are treated by one shear.
4. [Eliminate the bounded blocks](weighted.md) and use graph balls to finish the CSS proof for $h=0$.
5. [Allow arbitrary many exceptional sites](exceptions.md). Cut off the cost accounting at one level between $L$ and $2L-1$ for $L=\lceil\sqrt{n/(1+h)}\rceil$. Keep the entire forest deletion. The deep pivots then contribute a single additive term, and the largest individual cost is controlled. A single additional block suffices.
6. [Pass to arbitrary Pauli lists](pauli.md). A doubled CSS row can have weight above four. The proof handles this by discounting the two copies of each exceptional site and controlling the affected rows in the local count.

All arguments concern the ordinary minimum distance. Costs are used internally for lifting. The proof is analytic. The optional [finite checks](check.py) test necessary string constraints through length 18, piece budgets and pivot identities. Run `python3 -IB -Werror check.py` with Python 3.10 or later and compare [the output](checked.txt). These tests do not certify the general proof.

## Relation to previous results

The [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1806) allows arbitrary stabilizer generators of weight at most four. For the same smaller-incidence condition in CSS codes, [Hsieh, Li and Lin, Theorem 7.1](https://arxiv.org/pdf/2510.09601#page=41) give $kd=O(n\log n)$ without the weight-four hypothesis. The present estimate uses that hypothesis and remains a square-root bound even at $k=1$.

The graph argument builds on [Hastings](https://arxiv.org/abs/2308.10264) and [Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425), especially their [weighted estimate and marked-column criterion](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md). My earlier [#11042](https://github.com/OpenRSI-Foundation/physics-commons/issues/11042) and [#12131](https://github.com/OpenRSI-Foundation/physics-commons/issues/12131) addressed incidence four and several further patterns. The [previous path argument](https://github.com/QingyunQian/OpenProblemHunter/tree/48829b05c2cf6e755bf84fd40e7acb3f457591d6/problems/quantum-information/PC-090155-incidence-reduction) motivates the strings used here. The new connected-set estimate and lift remove the need to restrict how the heavy edges branch.
