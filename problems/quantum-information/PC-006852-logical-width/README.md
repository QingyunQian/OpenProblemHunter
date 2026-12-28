# PC-6852 · Logical width and bounded propagation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006852/) · [Main proof](proof.md) · [Checks](checks.md) · [Work log](log.md) · [Selected records](trace/README.md)

[Yueheng Shi, #11041](https://github.com/OpenRSI-Foundation/physics-commons/issues/11041) supplies the cyclic construction. This submission proves necessary conditions for the same per-generator model and addresses a stronger question about the width needed for dense generation. It does not claim the construction or a resolution of fixed-width existence.

## Main statements

* On $m$ identical blocks with $k$ free logical qubits per block, let $s$ bound each physical input's forward support over the generators. For the induced group to be projectively dense on all $mk$ logical qubits, the smallest and largest **classwise fractional disjointness** of a block must satisfy $\delta_{\min}\le s^{2k+1}$ and $\delta_{\max}\le s^{4k}$. The bounds are uniform in $m$ and allow unbounded compilation lengths.
* The proof controls gaps in two lists of successive minima. Weight is transported along the forward action and maximum site occupancy along the inverse action. A commutator estimate tests a basis from each list. The proof only needs the forward support bound.
* For Shi's register at concatenation parameter $r$, even adjoining arbitrary commuting logical Pauli constraints across registers and choosing entirely new generators requires at least $(r\log_s(15/7)-1)/2$ free qubits for $s>1$. This matches the order of the original width when $s$ is a constant. The statement assumes density on all the remaining logical qubits.

## Further results

[An example with a storage threshold](separation.md) separates the single-class obstruction from tests based on the global minimum and relative logical weight. [Input faults and physical support](cones.md) treats arbitrary joint faults on a stochastic support. It includes a converse bound on reverse influence and the structure at $s\le2$. [Single-call logical images](continuity.md) gives a finiteness criterion for general subspaces. Finiteness for individual operations imposes no bound on the length of products.

The main proof is analytic. To repeat the small examples on a CPU, run the following with standard Python 3.10 or later in this directory.

    python3 -B verify_width.py

Compare with [verified.txt](verified.txt). The tests do not certify asymptotics. The fault model uses ideal gates, physical input faults and ideal recovery between calls. This work contains no threshold claim for noisy syndrome extraction.
