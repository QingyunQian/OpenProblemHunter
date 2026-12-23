# A uniform lower bound in monitored Haar chains

For [PC-90566](https://github.com/OpenRSI-Foundation/physics-commons/issues/4136), set $\alpha=2q/(q^2+1)$ and $a=-\ln\alpha>0$. For every integer $1\le h\le\min(t,L/2)$ we prove

$$
\mathbb E\,\operatorname{Tr}\rho_A^2
\le \alpha^{(h-1)/2}\big(1+p(\sqrt q-1)\big)^{4h^2},
\qquad
\mathbb E S(\rho_A)\ge (h-1)a-4p h^2\ln q.
$$

There is no condition on the initial pure state. The bounds are uniform in the total duration, including arbitrarily late times.

In particular take $h=\lfloor\min(t,L/2,a/(16p\ln q))\rfloor$, omitting the last term for $p=0$. For $h\ge4$ the entropy bound is at least $ah/2$. Thus at $t\ge L$ we obtain a lower bound of order $\min(L,1/p)$ for sufficiently small $p$. At $p\le a/(8L\ln q)$ it is a volume law. The purity estimate gives exponential decay in $h$ if one uses $h\le a/[32p(\sqrt q-1)]$ as well. This also gives a high-probability minimum entropy bound by $\lambda_{\max}^2\le \operatorname{Tr}\rho_A^2$ and Markov. **The requested fixed positive rate remains open.**

## Localizing the random circuit

Take the last $h$ layers, numbering them $s=0,\ldots,h-1$. Initially mark every two-site gate on bond $(i,i+1)$ with $|i-L/2|\le h-1-s$. Take their forward closure on the circuit wires through the final time, including all measurement slots they reach. Count even the slots where the independent measurement coin will be off. All marked gates initially lie on at most $2h$ central sites. Their future expands by at most one site per end per step. Thus the closure contains at most $4h^2$ slots.

The complement is closed under taking predecessors. Evaluate it first, sampling its actual outcomes. This reordering respects the causal order, since incomparable operations act on disjoint wires. Conditional on this prefix the state on the resulting cut of the circuit is pure, possibly highly entangled. The remaining gates and masks are fresh. In particular no independence assumption about the **state** of the sites in the cone is needed.

Ignore the remaining measurements temporarily. The expected purity at the final cut is at most $\alpha^{h-1}$. Indeed the backward two-copy swap across a crossed Haar gate is replaced by the sum of the left-shifted and right-shifted swaps, each with coefficient $q/(q^2+1)$. Twirling projects onto identity and full swap on that bond, and the two coefficients follow by tracing against these two operators. Gates strictly within a side have no effect. After at most one idle layer, every path crosses a fresh gate in each preceding layer by brickwork parity. All required gates were marked initially and no path reaches an end before its last step. Each initial-cut swap expectation is at most one. The proof also works with any fixed single-site phases inserted between layers, since the swaps commute with identical local rotations on the two replicas.

## Born normalization and the cost of a record

Fix the masks in the closure and let $m$ be their number of actual measurements. At fixed gates write $X_b=p_b\rho_A(b)$ for each unnormalized final marginal, $Y=\sum_b X_b$. Discarding the record applies dephasing, equivalently an average over independent random powers of a diagonal clock unitary at each measured slot. Thus $Y$ is the average of the marginal states $Y_\theta$ of these phase-modified unitary circuits.

Write $P=\sum_{b:p_b>0}p_b\operatorname{Tr}\rho_A(b)^2$. Using purity at most one and Cauchy–Schwarz gives

$$
P^2\le\left(\sum_b\sqrt{\operatorname{Tr}X_b^2}\right)^2
\le q^m\sum_b\operatorname{Tr}X_b^2
\le q^m\operatorname{Tr}Y^2
\le q^m\mathbb E_\theta\operatorname{Tr}Y_\theta^2.
$$

The middle comparison uses nonnegative traces of products of positive operators. Average over the remaining gates and apply Jensen to get $\mathbb E P\le q^{m/2}\alpha^{(h-1)/2}$. Averaging the masks proves the first assertion.

For the sharper von Neumann bound the entropy of a mixture is at most the average entropy plus the Shannon entropy of its label, by the elementary classical-quantum entropy inequality. Thus

$$
\sum_b p_b S(\rho_A(b))\ge S(Y)-m\ln q
\ge \mathbb E_\theta S(Y_\theta)-m\ln q.
$$

After the gate average, the phase term is at least $(h-1)a$ by the unitary purity estimate and Jensen. Now $\mathbb E m\le4ph^2$. This proves the second assertion. Both arguments also show how to use a deterministic budget on the number of measurements in this region.

## Checks and prior work

Run `python3 cone.py` to check the geometry for 384 layer, length and parity choices. With NumPy installed run `python3 branches.py` to sum all 16 branches on a six-site chain and check the dephasing identity and successive purity comparisons. Neither check is used to extrapolate.

For the unmonitored Haar calculation see [Zhou and Nahum](https://arxiv.org/abs/1804.09737). For context see [Fisher et al.](https://arxiv.org/abs/2207.14280) and [the fixed-rate question](https://open-quantum-problems.vercel.app/p/B20). The contribution here is the finite-window bound with arbitrary earlier history and the localized cost for the normalized record.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
