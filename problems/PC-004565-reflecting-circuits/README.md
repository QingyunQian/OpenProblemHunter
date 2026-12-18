# PC-4565 · A one-site switch for the first reflected echo

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4565) · [Proof and sources](proof.md) · [Research log](log.md) · [Selected redacted tool calls and outputs](trace/commands.jsonl)

The answer is yes. The same entangling non-Clifford gate acts throughout an open chain of 13-level sites. A one-site gate at each idle end implements reflection. For any length, two-point functions at binary-encoded times reduce to quadratic Gauss sums. For powers of 13 the right reflector determines when the left end first remembers its initial condition.

| Right multiplier | First left-end signal in periods | Least full quantum period |
|---|---:|---:|
| 2 | 3L | 6L |
| 6 | L | 2L |

The table applies to L = 13, 169, 2197, … . One period has two layers. The proof treats the infinite bulk and the finite interval separately. The special lengths enter only in the sharp timing theorem.

## Reproduce

Run `python3 verify.py` in this folder with Python 3.9 or later. No external packages or data are needed. The [expected output](check_output.txt) comes from our own tests. The problem is under expert review and has no official checking program.

- [contract.py](contract.py) implements the phase-sensitive contraction for the explicit cubic gates. Given the period power from `power(L, sign, t)`, call `trace(Ut, e, v, d, m)` with the final and initial shift and character vectors in that order. Divide the 12 output integers by 13 to the power L and use them as coefficients of the powers 0 through 11 of exp(2πi/13).
- [verify.py](verify.py) independently enumerates every background for 264 small-system Weyl tests, verifies the signed wave identity on every coordinate vector for lengths 2 through 20 and checks first returns and periods. At L = 13 it also checks cubic phase cancellation as a polynomial, binary time 10^40 + 7 and the squared magnitude 13^(-13) of the first X,X echo for both signs. This last example distinguishes the shift probe from the unit diagonal signal.
- [probe.py](probe.py) optionally repeats the initial exploratory scan through L = 2197. It only tracks a single displacement and cannot by itself verify the quantum phase or prove minimality.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
