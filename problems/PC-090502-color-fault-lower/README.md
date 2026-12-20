# PC-90502 · A 32-CX lower bound for the 17-site color code

For the four equatorial targets in the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3717), we improve the interval from **[21, 97]** to **[32, 97]**. We also prove that at least three ancilla lifetimes end in an X measurement. Reuse and the number of ancillary wires are unrestricted. The exact minimum and the seven-site instance remain open.

[Proof](proof.md) uses only one- and two-location phase errors. The weight-four check span has codimension one in the check space. Lifting differences of undetected errors to that smaller quotient forces several distinct triples of X-readout patterns. Counting the other gates needed for eight independent checks then gives the bound.

## Reproduction

Use a standard Python 3.12 interpreter with assertions enabled.

~~~sh
python3 -B invariants.py
python3 -B crosscheck.py
~~~

The first run checks the small-code facts, shortened dimensions and final case arithmetic. The second repeats them and applies the label construction to an actual circuit. See [expected output](check.txt). It checks the phase-label constraints and the dimensions of the relation images. The universal step is mathematical and does not require a circuit search.

The 97-CX example in [example.py](example.py) comes from Fig. 8 of [Simsek, Macpherson, Self and Amaro](https://arxiv.org/abs/2611.04909v2), via the [original proposal and full fault replay](https://github.com/QingyunQian/OpenProblemHunter/tree/b7a5b024a5d91e11a915336ed15864d7bc829758/proposals/minimum-cnot-fault-tolerant-color-code-magic-state-preparation). C denotes CX, D denotes the inverse T gate. The label check ignores diagonal gates. The upper bound is prior work.

## Record of work

The [timestamped computational excerpts](trace/events.jsonl) record the check enumeration, short-span test, small cases, circuit cross-check and proof preparation. Private paths, unrelated work and administration are omitted. The working copy named previous.py in those commands was the proposal's verify.py. The initial 7-site circuit search gave no improvement and is outside this result.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Code Apache-2.0.
