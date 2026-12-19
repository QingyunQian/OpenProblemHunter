# PC-90398 · Sharp stability for the two cubic strain scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398) · [Full argument](proof.md) · [Exact polynomial certificate](check.py) · [Output](check.txt)

Yes. Writing $s$ for the larger tensor norm, we obtain $s^3 d(P,Q)^6\le C E(P,Q)$, hence $d(P,Q)^9\le 8 C E(P,Q)$. On normalized pairs the first four and first nine center moments of the respective scans control eight invariant coordinates with a uniform Lipschitz bound. We exclude nonzero secants and their zero-length limits by three rational polynomial gcd tests, then lift the invariants by one permutation and an even sign correction.

## Reproduction

Run `python3 -B -O check.py` with SymPy 1.14.0. The program raises an exception on a failed check even with optimization enabled. It takes no input files. The table of moments near the top is part of the proof and is independently checked by expansion against all 24 orientations. The three gcd outputs test successive exclusions of projective common zeros. No checker is supplied by the problem.

Xinglang Zhang and Zhiqing Cui give the moment formulation, earlier stability bounds and the ninth-order obstruction in [proposal #3438](https://github.com/OpenRSI-Foundation/physics-commons/issues/3438). This proves the missing uniform upper bound, including pairs which shrink and coalesce together.

[Proposal and problem data](https://github.com/OpenRSI-Foundation/physics-commons/issues/3438) · [Zhang and Cui, supporting note, especially §§13–15](https://github.com/DelicateNorman/cubic-strain-spectra/blob/7d7ea4853beac57597ad5400343579116e85e750/proof.md).

[Work log](log.md) · [Selected redacted records](trace/commands.jsonl)

Text and data under CC BY 4.0, code under Apache-2.0.
