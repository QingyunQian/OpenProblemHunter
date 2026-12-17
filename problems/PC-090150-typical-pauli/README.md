# PC-90150 · Deterministic linear Pauli lists for almost all graphs

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90150) · [Proposal #1680](https://github.com/OpenRSI-Foundation/physics-commons/issues/1680) · [Previous result #2044](https://github.com/OpenRSI-Foundation/physics-commons/issues/2044)

**Partial result for expert review.** A deterministic polynomial bit-time procedure produces $O(n)$ Pauli settings with rational weights and a sufficient rank certificate for gap at least $0.51$. On $G(n,1/2)$ the certificate succeeds except with probability $\exp(-\Omega(n))$ over the graph alone. The same holds simultaneously under $o(n/\log n)$ adversarial edge changes. The general all-input problem remains open.

* [Proof](proof.md). Group five primary checks. Split an extra target into compatible secondary checks. In a random alternating matrix the obstruction to this split is exponentially unlikely. The proof includes a deterministic balancing step and a counterexample to unconditional success of a single rank test.
* [Reference construction](construct.py). Input a list of integers with bit $j$ of entry $i$ equal to $A_{ij}$. The return value of construct(A) is a success flag and a dictionary from Pauli settings to exact rational weights. The complete construction has very large asymptotic constants. For $n\le3$ it uses the full $4n$-bit cube, an exactly unbiased list with no shift. This bounded-size shortcut has no effect on the asymptotics.
* [Finite checks](test.py) and [output](check_output.txt). Direct syndrome enumeration on all two- and three-site graphs, all 16,384 four-site graph/label-pair cases, line intersections, frequency bounds, a star obstruction and small coding controls. The rank flag can be false even when the returned list has gap above 0.51.
* [Pilot](pilot.py) and [output](pilot-output.txt). Seeded comparisons of the rank condition for one triple per graph. These are diagnostics only. The proof supplies the asymptotic probability estimate. The pilot does not sample the full deterministic list.
* [Work log](log.md) and [selected records](trace/README.md).

### Reproduction

From this directory use Python 3.10 or later with the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -ISB test.py
python3 -ISB pilot.py
~~~

The problem has no official checker. The finite controls do not run the very large list on large graphs.

### Sources and attribution

[Li, Wu, Li and Zhu, Propositions 2 and 3](https://arxiv.org/pdf/2612.17315v1) give a randomized construction on typical graphs and deterministic general parity lists. [Zhang and Cui, #2044, pinned proof](https://github.com/DelicateNorman/pc-90150/blob/ff18f5ccbd28fb61699df8a592a7d28057d81265/proof.md) give the earlier low-weight criterion, joint small-bias method and concatenated code construction. See also their [reference program](https://github.com/DelicateNorman/pc-90150/blob/ff18f5ccbd28fb61699df8a592a7d28057d81265/construct.py). The five-direction target split, rank certificate, translation argument and counting proof for typical graphs are the results here.

OpenAI GPT-6 in Codex assisted with research, proof development, implementation and writing. Text and data are licensed CC BY 4.0. Original code is licensed Apache-2.0.
