# PC-90147 · Three independent Pauli checks suffice for exclusion

**Qingyun Qian** · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[Four-page proof](three.pdf) · [LaTeX](three.tex) · [Exact verifier](check.py) · [Integer dual witnesses](dual.json) · [Companion result for four checks](../PC90147.pdf)

Any exact three-dimensional quantum code on seven qubits correcting one arbitrary error can have at most two independent Pauli stabilizers in any common local axes. This excludes every three-plane inside every sixteen-dimensional stabilizer subspace. The [unrestricted question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1803) is open. The quantitative leakage bound in the companion result applies to four checks.

## Reproduction

Run `python3 -BIS check.py` from this directory with Python 3.10+ and compare [results.txt](results.txt). Only the Python standard library is used. The executable part checks the enumerator coefficients, all local syndrome orbits, the hypotheses of each rank or grid reduction, and all coefficients and sign restrictions of the 31 integer witnesses. The proofs of the reductions in the note require mathematical review.

For optional rediscovery, copy this directory to a temporary working directory and run `OPENBLAS_NUM_THREADS=1 python3 -B search.py` there with NumPy and SciPy available. Compare `rediscovered.json` to `dual.json`. On other solver versions the witnesses can differ. To validate new witnesses place the rediscovered JSON and a copy of check.py together in a fresh directory with that JSON named dual.json and run the verifier there. The development run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

For indexing, cosets are numbered from zero in increasing order of their least representative. Labels are seven two-bit digits with low qubit first. Local two-bit labels have the usual alternating form. The verifier recomputes all constraints invoked by the certificates. The grid uses two planes with nonidentity indices (13,67,78) and (17,79,94) in orbit 55. The final positive-semidefinite rank argument depends essentially on the code dimension being three.

Text and data CC BY 4.0. Original code Apache-2.0. OpenAI GPT-6 via Codex assisted with derivation, development, verification and drafting. See [selected records](trace.jsonl). Exact settings and a complete native trajectory are unavailable. No official verdict is claimed.
