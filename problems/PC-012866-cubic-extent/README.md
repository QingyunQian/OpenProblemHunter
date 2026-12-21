# PC-12866 · When hereditary cubic hypergraph states have polynomial stabilizer extent

**Revision.** The cubic equivalence and the stronger existential obstruction follow by combining earlier results. [The amended proof](proof.md) separates those deductions from the explicit algorithm, its improved cubic support bound and the bounded-pair higher-arity theorem.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12866) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[The theorem](proof.md) settles the extent alternative in arity three, including unrestricted triples. Polynomial extent collapses to constant extent on these hereditary families. The positive side has an effective adaptive Pauli simulator. A higher-arity extension assumes bounded pair incidence among edges of size at least four. General sampling hardness and unrestricted higher arities remain open.

On a CPU using Python 3.12 with assertions enabled run

~~~sh
python3 -B verify.py
~~~

The program tests both the zero-space and diagonal outputs. Small examples test actual coset phases and trilinear bias. Larger ones use finite differences on the original and induced phases to check the three lists returned by the algorithm. All claims in the proof are analytic.

Text and data CC BY 4.0. Original code Apache-2.0.
