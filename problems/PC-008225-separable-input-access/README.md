# PC-8225 · Simulation hardness at depth-one entanglement with entrywise explicit, locally mixed inputs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Even at $k=1$, simulation to error $1/8$ implies $\mathrm{NP}=\mathrm{RP}$ for diagonal inputs specified by polynomial-time exact entry functions. The inputs can be full rank, maximally mixed on every subset of up to $(1/2-o(1))N$ qubits, and at trace distance tending to $1/2$ from white noise. A uniform CNOT circuit reads one qubit.

The hardness resides in input access. This settles the literal succinct-description version only. Preparing the ensemble from simple product inputs with the same promise, and the one-clean-qubit question, remain open here.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The exact test certifies all small marginals by the row weights and enumerates the input and full reversible readout on a small instance. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-8225](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8225)
- [Jozsa and Linden, On the role of entanglement in quantum computational speed-up](https://arxiv.org/abs/quant-ph/0201143)
- [Reopening the one clean qubit case of a semi-grand challenge](https://arxiv.org/abs/2611.05046)
- [Trevisan, complexity notes, Section 7.1, Valiant–Vazirani reduction](https://theory.stanford.edu/~trevisan/notes/complexitynotes02.pdf)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
