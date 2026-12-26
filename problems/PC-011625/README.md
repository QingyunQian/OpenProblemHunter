# PC-11625 · The four-output classical EJM bilocal bound is exactly 3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11625) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For arbitrary independent sources with Bob’s four legal signs, the classical maximum at Z=0 is exactly 3. More generally S/3−T≤3+5Z if the six end-party one-body means vanish. Two small rational dual certificates and an explicit attaining model suffice.

No symmetry of the classical model is assumed. Mark a largest antipodal weight on Alice’s side and a smallest one on Charlie’s side. This leaves only two types of mark pairs, each with ten uniform supports at either end. After maximizing over the four permitted Bob outputs, the two corrected scores obey 200 exact product inequalities.

## Reproduction

Run `python3 verify.py` and `python3 integer_check.py` from this directory using Python 3.9+ standard library. Compare [both tables](trace/check.txt) and the [integer slacks](trace/integer.txt). To reconstruct the discovery search, run `python3 tri.py` then `python3 two.py` in trace with NumPy and SciPy. LP dual minimizers need not be unique.

The proof addresses the full Z=0 question. For biased ends at nonzero Z I do not claim the coefficient 5. Linear programming found the certificates but is not needed to verify them.

## Sources

[Tavakoli, Gisin and Branciard](https://arxiv.org/abs/2006.16694), [network review](https://arxiv.org/abs/2104.10700), [Klep, Magron and Volčič](https://arxiv.org/abs/2306.05761). The latter comparison in PC-11625 permits more than four Bob outputs.
