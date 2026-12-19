# PC-90412 · Equal one-qubit spectra and symmetry restrictions

**Partial result.** [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90412) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3635)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

The question is whether a complex seven-qubit code of dimension 25 can detect every one-qubit error. The results below restrict any such code. The choice between 24 and 25 remains open.

| Scope | Necessary condition | Evidence |
|---|---|---|
| Every binary distance-two code with $n\ge3$ and $K>3\cdot 2^{n-4}$ | The one-qubit marginals all have the same spectrum. At $(n,K)=(7,25)$ every pair has a common saturation subspace of dimension at least four. | [Theorem 1, direct rank argument](proof.md#theorem-1) |
| Impure seven-qubit candidate | Its group of local product symmetries modulo scalar phases is trivial, $C_2$ or $C_3$. | [Theorem 2](proof.md#theorem-2) |
| Candidate admitting a projective order-eight local product symmetry | After a scalar adjustment the representation on the code is three regular representations of $C_8$ and a trivial representation. | [Charge argument and integer certificates](certificates.md) |

The first result uses the detection equations alone. The latter two results use specific inputs from Chucheng Xiang, [Sum-of-squares barriers, coupled degree-six relaxations, and Clifford-hierarchy local symmetries for seven-qubit error detection](https://aixiv.online/pdf/2612.07093), version 2.0.0 dated 19 December 2026, Theorem 2 and Section 8.1. The PDF used has SHA-256 `ce4b05b1b17192a33d9dac7c428ab90212f689200daef538ebca8dbc676ff10c`. Earlier versions have different numbering and conclusions.

## Replay

With Python 3.12, NumPy and SciPy, run this command in this directory with assertions enabled.

    python3 verify_all.py

The last line should read `PASS 33 integer certificates and 3 numerical positive controls`. The [saved output](verified.txt) also reports the residual margins. The [witnesses](certs/) contain integer arrays only. Each inequality in the exclusion step is checked with integer arithmetic. The cat-state controls use numerical eigensolvers separately. No SDP solver is needed to check the certificates.

- [Enumeration](batch.py) and [moments](moments.py) construct the profiles and the scalar constraints.
- [Positive matrix blocks](strength.py) and [integer verifier](conic.py) build and check the separating functionals.
- [Control cases](control.py) exercise the model on three explicit smaller codes.
- [Research log](trace/log.md) and [dated records](trace/events.jsonl) describe the search and the unresolved cases.

Replay was tested with Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1 on CPU. The optional search uses SCS 3.4.0. To repeat a search, use a separate copy of the scripts with an empty certs directory and run e.g. `python3 batch.py 1122444 x puncture scs`. The search skips existing witnesses. Solver outcomes alone do not establish any of the exclusions.

Text and data are available under CC BY 4.0. Code is available under Apache-2.0.
