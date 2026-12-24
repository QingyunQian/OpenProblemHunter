# PC-3857 · Uniform entanglement-breaking time in an explicit near-infinite-temperature Pauli regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For Pauli rates differing from a common rate by relative error at most $\epsilon$, the encoded channel is entanglement breaking at the stated time under either sufficient condition. For $r=M=7$ the original condition allows about $2.12\times10^{-16}$, and a sharpened comparison at $\log(60)/(4\gamma)$ permits $1.79\times10^{-9}$. The proof is dimension independent and uses neither topological order nor an energy barrier. General finite temperatures remain open.

[Read the argument](submission/proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3857) · [Research log](log.md)

Run `python3 submission/check.py` from this directory with Python 3.12, NumPy 2.5 and SciPy 1.18 available. See [recorded output](check_output.txt). The analytic scope and remaining questions are stated in the proof. Checks are illustrative unless specified otherwise. No laboratory data are claimed.

Developed with OpenAI Codex (GPT-6) for literature search, derivation, drafting and computation. Text and data CC BY 4.0, code Apache-2.0.

## Revision

I made the smallness restriction explicit and added a stronger bound by keeping the evolving baseline when estimating absolute path weights. I give both the requested seven-site example and the nine-site support for all three toric-code Paulis. The comparison with Temme distinguishes the entanglement-breaking criterion on encoded inputs from a relaxation estimate.

[Updated argument](submission/proof.md). Revision assisted by OpenAI Codex (GPT-6).
