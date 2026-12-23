# PC-90482 · Exact adaptive T-count 10 for five-qubit controlled Z and a lower bound of 11 for six qubits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

The exact worst-branch adaptive cost satisfies $`T^*(5)=10`$ and $`11\le T^*(6)\le14`$. Even a single postselected preparation branch from nine T states for the five-qubit target, or ten for the six-qubit target, is impossible. There is no bound on the number of clean stabilizer ancillas in these exclusions.

This is a full resolution of the five-qubit milestone and a partial result on the general problem. The two implementations share the orbit search. They use different orderings and compute the signed Pauli tests independently. No postselection is used for the upper bounds.

[Proof](proof.md) · [Output](check_output.txt) · [Log](log.md) · [Tool excerpts](trace/events.jsonl)

## Reproduction

Use GNU C++17 with OpenMP on a Linux CPU server and Python 3.10 or later. Keep assertions enabled. Choose the thread count for the available CPUs. The script compiles and runs both implementations. The full test took about eight minutes on the test server with 16 threads, with concurrent load.

~~~sh
OMP_NUM_THREADS=16 python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

For the four-qubit positive control and the complete five-qubit test only, add the argument `quick` to verify.py. The six-qubit run is the expensive part. The two builds use different label orderings. Each checks the independently computed number of ordered generator lists. The source files are [magic.cpp](magic.cpp) and [alternate.h](alternate.h).

## Sources

- [PC-90482](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90482)
- [Proposal and reviewer discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/3701)
- [Balada Gaggioli and Mareček, projection methods](https://arxiv.org/abs/2610.31115)
- [Beverland et al., stabilizer nullity and lower bounds](https://arxiv.org/abs/1904.01124)
- [Gidney and Jones, six-T CCCZ](https://arxiv.org/abs/2106.11513)
- [Gidney, temporary AND](https://arxiv.org/abs/1709.06648)

OpenAI Codex assisted with research, writing and verification. Original text and data under CC BY 4.0 and original code under Apache-2.0.
