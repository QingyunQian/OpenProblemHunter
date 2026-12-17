# PC-90144 · Equal thirds for Choi rank at most d+2

**Qingyun Qian** · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

[Proof](equal.pdf) · [LaTeX](equal.tex) · [Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1784) · [Numerical checks](examples.py)

Consider any complex quantum channel from input dimension d at least three to output dimension three. If its Choi rank is at most d+2, it is an equal mixture of three channels each of Choi rank at most d. For a qutrit input this includes rank five, with no symmetry or regularity assumption. The full problem includes higher ranks and other output dimensions.

The proof reduces the problem to arbitrary real linear maps on Hermitian matrices. Two successive rank losses each need two scalar synchronization equations. The four equations live on the fivefold join of a cyclic group of order three. Both exceptional sets in the two perturbation steps have codimension at least five. In the second step the extra scalar row allows an equivariant choice even when the original constraint matrix changes rank. The limiting argument uses the residual after normalization.

## How to check

The theorem needs mathematical review. Key checks are the dimension of the join, simplicity only at simultaneous first maxima, surjectivity of the perturbed restriction throughout the open simple locus with positive maxima, the bounded cutoff at its boundary, and a uniform lower bound on the second common maximum. The argument is existential and gives no convergence guarantee for a numerical search.

The optional numerical audit starts from complex random Stinespring isometries and solves a factorized least-squares system. Run `OPENBLAS_NUM_THREADS=1 python3 -B examples.py` with NumPy and SciPy. To reproduce the proposal checks as well, download the [original verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/a45bf1447b1f8688c9db51ea4e966d96c4eb8f49/proposals/audenaert-ruskai-choi-rank/verify.py) and append its path to the command. Its SHA-256 digest is `bd33df49a462a4811c2896ab93fdb505127475925cbef5542c925178d23b0a8d`. The supplied [results](results.txt) used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The largest residual is the maximum Frobenius norm over the average error and the three trace-preservation errors. Small platform differences are expected. This verifier checks examples only.

The channel problem and the earlier results are credited in the proof. Dold's theorem is used in the form of Theorem 6.2.6 of Matoušek. OpenAI GPT-6 via Codex assisted with the derivation, source lookup, drafting and tests. Exact reasoning settings and a full native trajectory are unavailable. The [selected run records](trace.jsonl) include approximate UTC work windows. Text and data CC BY 4.0. Original code Apache-2.0.
