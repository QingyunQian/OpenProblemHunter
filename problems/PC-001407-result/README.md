# PC-1407 · A three-dimensional layout theorem and a global-qubit decoding threshold for Brell codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local embedding, decoding and perturbative stability of Brell’s fractal product codes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1407)

**Partial result**. Parts (i) and (ii) completely. For (iii) a finite-order selection rule and an exponentially small bound at small total perturbation norm. Stability at fixed local strength remains open.

A multiscale random displacement and local lemma give a bounded-density bounded-range layout exactly for carpet product dimension below three. A syndrome-only polynomial decoder protects the extended qubit with stretched exponential suppression under local stochastic Pauli noise. It need not recover any puncture qubits.

This is partial on the three-part card. Perfect syndrome and single-round Pauli noise are assumed. The layout is existential with large constants. The perturbative conclusion does not give fixed local strength stability or thermal self-correction.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
