# [PC-14337 · A three-profile bound for extremal PPT entanglement of symmetric qubits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14337)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Four certified profiles at six qubits, eight at seven and ten at eight

**Full solution.** The proposed bound is false. For six qubits all four profiles $`(7,12,r,s)`$ with $`r,s\in\{13,14\}`$ occur. I supply integer-checkable certificates of exact PPT ranks and extremality in the full complex problem. There are also eight certified profiles at N = 7 and ten at N = 8. Each certified point lies in a positive-dimensional family. Table II of Tura et al. found the two six-qubit profiles with r = 14. The two with r = 13 supply the additional profiles.

Run `python3 -IB check.py` with centers.json. A contraction proof and exact integer inequalities establish all 22 profiles without eigenvalue thresholding. A separate optional NumPy calculation checks the full computational basis.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10+ standard library for the proof, NumPy and SciPy for exploration. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

J. Tura et al., Entangled symmetric states of N qubits with all positive partial transpositions, https://arxiv.org/abs/1206.3088, Sec. on extremality and Table II, for the rank-reduction approach and empirical observations. The present examples go beyond the profiles returned in that search.

Background on symmetric states from the problem, https://arxiv.org/abs/1706.09423 and https://arxiv.org/abs/2506.10185.

Text and data CC BY 4.0. Code Apache-2.0.
