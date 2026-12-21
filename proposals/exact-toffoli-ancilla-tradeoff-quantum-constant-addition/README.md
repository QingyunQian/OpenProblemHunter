# What is the sharp worst-case Toffoli coefficient of constant addition with one clean helper and destructive X measurements?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

For $n\ge4$, $0\le c<2^n$, implement $|x\rangle|0\rangle\mapsto |x+c\bmod 2^n\rangle|0\rangle$ with exactly n data wires and one clean helper, unrestricted connectivity, no borrowed storage. Allow X, CX, CCX, destructive X-basis measurement on a live wire followed by reset to zero before reuse, and Z or CZ sign corrections controlled by affine functions of prior outcomes. No other adaptive quantum gates. No postselection. Each complete branch map restricted to the input subspace must be a scalar multiple of the specified isometry with input-independent scalar and total squared moduli one. For each circuit count the **maximum** number of CCX on a nonzero branch. Let $T(n,c)$ be the minimum. Determine
$$\limsup_{n\to\infty} n^{-1}\max_c T(n,c).$$

## Best known result

Luo and Li, Theorem 1, give a linear-size unitary implementation with one ancilla. With no spare wire a destructive measurement loses rank on the full input, which cannot be repaired by later gates in that branch. Without such measurements the available permutations are even on n bits, while increment is odd. Diagonal phases do not change this. Thus one helper suffices and is sometimes necessary. On an increment branch, output bits are Boolean functions computed by XORs and CCX products, with resets replacing bits by constants. The high bit has degree $n-1$, so the usual multiplicative degree bound gives at least $n-2$ products. Hence the requested coefficient is at least one and finite.

## Why it matters

The resource question at minimum possible workspace is how much coherent carry propagation and cleanup cost in the worst case. Encoded offsets and histories of additions are outside this target.

## How an answer can be checked

Give a uniform asymptotic upper bound and a matching subsequence lower bound for this same branch model. A strict lower coefficient greater than one is a meaningful intermediate result. Linear size or a proof of the one-helper threshold alone is already known. The calibration illustrates fixed circuits only.

## Sources

- T. G. Draper, *Addition on a Quantum Computer* (2000), https://arxiv.org/abs/quant-ph/0008033.
- S. A. Cuccaro, T. G. Draper, S. A. Kutin, and D. P. Moulton, *A new quantum ripple-carry addition circuit* (2004), https://arxiv.org/abs/quant-ph/0410184.
- Y. Takahashi, S. Tani, and N. Kunihiro, *Quantum Addition Circuits and Unbounded Fan-Out*, Quantum Inf. Comput. **10**(9&10), 872–890 (2010), https://doi.org/10.26421/QIC10.9-10-12, https://arxiv.org/abs/0910.2530.
- T. Häner, M. Roetteler, and K. M. Svore, *Factoring using $2n+2$ qubits with Toffoli based modular multiplication*, Quantum Inf. Comput. **17**(7&8), 673–684 (2017), https://doi.org/10.26421/QIC17.7-8-7, https://arxiv.org/abs/1611.07995.
- C. Gidney, *Halving the cost of quantum addition*, Quantum **2**, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74, https://arxiv.org/abs/1709.06648.
- T. Khattar and C. Gidney, *Rise of conditionally clean ancillae for efficient quantum circuit constructions*, Quantum **9**, 1752 (2025), https://doi.org/10.22331/q-2025-05-21-1752, https://arxiv.org/abs/2407.17966.
- C. Gidney, *A Classical-Quantum Adder with Constant Workspace and Linear Gates* (July 2025), https://arxiv.org/abs/2507.23079 (Sections 1–3, Eq. 8, Figures 2–6).
- A. Epperly, I. H. Kim, and M. Lee, *Encoded reversible addition in constant Toffoli depth* (October 2026), https://arxiv.org/abs/2610.41142.
- Live exact-verified finite-instance benchmark: QArena `constadd` leaderboard (`add20-d6b5b-a3`: `54` vs Gidney baseline `67`; `add20-d6b5b-a1`: `192`; `add20-d6b5b-a10`: `25`, accessed December 19, 2026), https://qarena.ai/b/constadd.
- [Luo and Li, Theorem 1](https://arxiv.org/abs/2612.03014v1).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
