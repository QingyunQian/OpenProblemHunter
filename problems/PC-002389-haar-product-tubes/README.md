# PC-2389 · Polynomial gains beyond the square root for Haar products by a uniform subspace tube bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Let $D=2^{n/2}$. For every fixed polynomial $p\ge n^3$ eventually and $\delta=2^{-p(n)}$, with probability $1-2^{-\Omega(Dp(n))}$ the product rank exceeds $Dp(n)/(16n^2)$ and hence exceeds the geometric mean of the two same-tolerance ranks by a factor larger than $p(n)/(16n^2)$. Exact rank is $D^2$ almost surely. The key is a bound on the measure of a tube around any fixed subspace under the product Haar law. A maximal-volume selection controls directions with anomalously large fibers.

Any prescribed polynomial multiplier can be reached by choosing the precision polynomial. A fixed positive exponent gain at polynomial precision remains open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Integer checks cover the codimension choice and finite failure exponents. The probability bound is analytic. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-2389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2389)
- [Quadratic lower bounds on the approximate stabilizer rank](https://arxiv.org/abs/2305.10277)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
