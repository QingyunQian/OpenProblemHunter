# PC-13255 · Redundant records and local thermalization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13255) · [Proof](proof.md) · [Research log](log.md) · [Trace](trace/development.jsonl) · [Output](check_output.txt)

At fixed finite volume, the example uses a product initial state, a fixed spatial arrangement of qubits, a time-independent nonlocal Hamiltonian, and an infinite-temperature target. One can prescribe the loss of all common random labels before, at, or after single-window thermalization. Testing all distant pairs imposes a stronger constraint. Even the full uninterrupted pure-state trajectory need not determine future sensitivity to an earlier dephasing intervention.

Run the supplementary checks on a remote CPU with Python 3.12 and assertions enabled.

~~~sh
python3 -B verify.py
~~~

The script checks the graph columns by integer partial traces, the probability gap by rational arithmetic, and a finite sample of clock tails by floating-point evaluation. General statements are proved in the manuscript. Text and data CC BY 4.0. Original code Apache-2.0.
