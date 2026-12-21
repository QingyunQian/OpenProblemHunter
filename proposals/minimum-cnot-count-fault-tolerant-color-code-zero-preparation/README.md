# Minimum CNOT counts for strict two-fault-tolerant logical zero preparation on the 17- and 19-qubit color codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Use the fixed self-dual binary CSS check supports COLOR17_H and COLOR19_H in the pinned script, with all checks positive and logical zero fixed by all Z operators from $\ker H_X$. For each code determine the smallest CNOT count among the following fixed postselected circuits with unrestricted connectivity and any finite number of ancillas.

All wires begin inactive. RZ and RX prepare zero and plus on inactive wires. X, Z and CX operate only on live wires, CX on distinct wires. Destructive MZ and MX deactivate a wire and append one reported bit. Resets may reuse inactive wires. At termination all data wires 0 through n−1 are live. Remaining auxiliaries may be discarded. No conditional gates, physical feedforward corrections, table lookups or idle fault locations are in this fixed-circuit question. Accept exactly when every specified XOR of distinct zero-based reported bit indices has the required binary value. Every noiseless record must accept and produce the target exactly.

For each $s=1,2$ faults on distinct operations, require every accepted record to have residual X and Z weights separately at most $s$ after minimization modulo $\operatorname{row}(H_X)$ and $\ker H_X$ respectively. Fault alternatives are X after RZ, Z after RX, a reported-bit flip for a measurement, a nonidentity Pauli after a physical Pauli, or any nonidentity two-qubit Pauli after CX.

## Best known result

The pinned circuits give verified upper bounds of 48 and 72 CNOTs. The 23 and 27 unitary preparation costs in arXiv:2408.11894 (Table 1, §VII.1.1) are heuristic upper bounds for a different, noiseless optimization. They are not lower bounds. The 50-two-qubit-gate nineteen-qubit preparation of arXiv:2611.18504v2 Table 1 certifies only the X component. The missing Z check matters under the stated contract.

## Why it matters

Does each strict fault-tolerant minimum exceed its respective noiseless reference of 23 or 27? The answer measures the overhead of verification without assuming the noiseless counts optimal.

## How an answer can be checked

For an exact minimum give a verified witness and a lower bound covering every allowed circuit, including all finite ancilla counts and permitted reuse. Submit a JSON object with exactly qubits, ops and accept. Run python3 verify.py --code color17 --check-json FILE or select color19. Each acceptance equation contains bits and value. Repeated indices are invalid, including the former [6,6]=0 bypass on the 48-CNOT circuit. Both noiseless and propagated-fault masks use XOR. A result for adaptive circuits needs separate branch verification and cannot be compared as a fixed-circuit witness.

## Sources

- H. Goto, *Minimizing resource overheads for fault-tolerant preparation of encoded states of the Steane code*, Sci. Rep. **6**, 19578 (2016), https://doi.org/10.1038/srep19578.
- C. Chamberland and M. E. Beverland, *Flag fault-tolerant error correction with arbitrary distance codes*, Quantum **2**, 53 (2018), https://doi.org/10.22331/q-2018-02-08-53, https://arxiv.org/abs/1708.02246 (Appendix H color-code layouts).
- C. Chamberland and A. W. Cross, *Fault-tolerant magic state preparation with flag qubits*, Quantum **3**, 143 (2019), https://doi.org/10.22331/q-2019-05-20-143, https://arxiv.org/abs/1811.00566.
- R. Zen, J. Olle, L. Colmenarez, M. Puviani, M. Müller, and F. Marquardt, *Quantum Circuit Discovery for Fault-Tolerant Logical State Preparation with Reinforcement Learning*, Phys. Rev. X **15**, 041012 (2025), https://doi.org/10.1103/gqpr-dgz7, https://arxiv.org/abs/2402.17761.
- T. Peham, L. Schmid, L. Berent, M. Müller, and R. Wille, *Automated Synthesis of Fault-Tolerant State Preparation Circuits for Quantum Error Correction Codes*, PRX Quantum **6**, 020330 (2025), https://doi.org/10.1103/PRXQuantum.6.020330, https://arxiv.org/abs/2408.11894 (Tables 1–3 and Section VIII Conclusion).
- D. Forlivesi and D. Amaro, *Flag at origin: a modular fault-tolerant preparation for CSS codes* (2025), https://arxiv.org/abs/2508.14200.
- E. Weilandt, T. Peham, and R. Wille, *Synthesis of fault-tolerant state preparation circuits using Steane-type error detection*, Phys. Rev. A **114**, 052429 (2026), https://doi.org/10.1103/y9ln-b4t9, https://arxiv.org/abs/2601.13313.
- B. Criger, A. Hankin, J. J. Burau, and A. R. Perry, *Automated Flag-based Fault-Tolerant State Preparation using Integer Linear Programming* (2026), https://arxiv.org/abs/2607.22498.
- B. Poór, A. B. Khesin, S. M. Li, B. Rodatz, J. van de Wetering, and R. Yeung, *SpiderCSS: Scalable Fault-Tolerant CSS State Preparation* (2026), https://arxiv.org/abs/2610.03714.
- L. Schmid and R. Wille, *Generalizing and Combining Check Constructions: Design-Space Exploration for Fault-Tolerant Quantum State Preparation* (2026), https://arxiv.org/abs/2611.25107 (Table I).
- Live verification benchmark record: QArena `ftprep` board (`color17-t2`, `color19-t2`), https://qarena.ai/b/ftprep/ (verified December 19, 2026: best known $2$-FT CNOT counts $48$ for $[[17, 1, 5]]$ and $72$ for $[[19, 1, 5]]$).
- [Noiseless preparation](https://arxiv.org/abs/2408.11894) and [agentic synthesis, Table 1](https://arxiv.org/abs/2611.18504v2).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
