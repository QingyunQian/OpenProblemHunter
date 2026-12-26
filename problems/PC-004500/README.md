# PC-4500 · Strict third-moment gap gains for every cycle at local dimensions 3 through 8

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4500) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For each d from 3 to 8 a certified single fixed oriented gate improves the random-edge Haar third-moment gap by a factor at least 1+r/2 for every n≥3. At d=3 this gives 1.0015. All six relative gains are independent of chain length.

Resolves the random-edge k=3 question for six nonqubit dimensions with exact algebraic unitaries. The proof bounds the numerical range without assuming the dressed gate is Hermitian.

## Reproduction

Run `python3 verify.py` beside `gates.json` with NumPy and SymPy. [Certificate results](trace/check.txt).

Partial for PC-4500. The remaining dimensions, brick-wall updates, higher moments and a common gate for all moments remain open here.

## Sources

[Fixed gates](https://arxiv.org/abs/2410.24127), [local third moment](https://arxiv.org/abs/2411.04898), [second-moment optimization](https://arxiv.org/abs/2607.29551).
