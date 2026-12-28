# Fixing whole rows gives a decidable oracle

**Strengthening.** An oracle in the [theorem](proof.md) can itself be decided in deterministic space $`O(2^n)`$ on addresses of length $`n`$. In this construction a description of length $`t`$ with time allowance $`2^t`$ can be read with a constant number of quantum oracle calls of length $`O(t\log(t+2))`$ and polynomial processing time. Alternatively, for each fixed $`\alpha>0`$ one can construct an oracle for the same two equalities in deterministic space $`O(2^{n^\alpha})`$, allowing a larger polynomial query length. Each such choice gives a separate oracle.

The issue with an effective construction is that even one computation may read a row due to be chosen much later. We track the probability of **all** the required answer tests under independent fair bits in the unchosen rows. At each step we permanently fix an entire row. A comparison inequality guarantees an option with enough probability left. Only an approximation to this probability is needed for finding such an option.

## 1. Width and two estimates

Keep the formats, clocks and threshold of Sections 1–2 of the [proof](proof.md), changing the coordinate length from $`t^3`$ to

```math
m_t=2Ct\ell_t,\qquad \ell_t=\lceil\log_2(t+2)\rceil
```

for a sufficiently large absolute integer $`C`$. Thus $`N=2^{m_t}`$, $`r=2^{5t}`$, and the raw address length is $`n_t=m_t+7t+3`$. In particular $`\sqrt N`$ is an integer, so one can test the condition $`b\overline Z\ge 1/32`$ exactly by integer sums. For each row the distributions $`D_b^*`$ of Section 2 will be used only in an existence argument.

Use $`\delta_t=\exp(-2^{3t})`$ and $`\eta_t=2^{-2^{3t}}`$. A test $`F`$ is the conjunction of any set of specified answers $`A_y=a_y`$ for descriptions up to length $`t`$, possibly with some raw bits fixed. It uses unbounded fan-in AND and OR with literal negations, depth $`d=O(\ell_t)`$ and size bounded by $`S`$ with $`\log S\le 2^{O(t)}`$, by Section 4. We can count wires, inputs at all addresses up to length $`2^t`$ and one whole row of parameter $`t`$ in this bound. The constants are uniform in $`C`$ once the starting length is taken large enough depending on $`C`$. Indeed the transcript bound comes from the clocks alone, and $`m_t+5t+1`$ is eventually at most $`2^t`$ for any fixed $`C`$.

* **One row.** Fix all other rows and leave a fresh row of parameter $`t`$ free. By Section 3, for either $`b`$,

```math
\Pr_{D_b^*}[F]\ \ge\ \tfrac34\Pr_U[F]-2\delta_t.                 \tag{1}
```

The only width check to redo there is $`M/\sqrt N=o(1)`$. Its estimate $`M\le 2^{K_0t\ell_t}`$ uses the depth and log-size bounds just given. Take $`C>K_0`$. The concentration bound for validity uses $`r`$ and is unchanged.

* **All unfixed bits.** If we want $`\Pr_U[F]`$ under independent fair values of **all** remaining raw bits, a $`k_t`$-wise independent distribution with fair marginals suffices up to additive error $`\eta_t`$, where

```math
k_t=2^{K_1t\ell_t}
```

for a large enough absolute integer $`K_1`$. Here we apply [Harsha and Srinivasan, Corollary 14](https://arxiv.org/pdf/1604.08121#page=8), with independence bound $`(\log S)^{O(d)}\log(1/\eta_t)`$. The logarithm of this bound is $`O(t\ell_t)+O(t)`$. This use of the depth dependence is important since $`d`$ grows. One can increase the size bound to include all input variables and to have $`S\ge\log(1/\eta_t)`$.

Choose $`C`$ also sufficiently large that $`k_t(2^t+2)\le 2^{m_t}`$ above the cutoff. All these constants and the cutoff are fixed once, independently of the query to the eventual oracle.

## 2. A finite maximization at every step

Process descriptions above the cutoff in order of length, then lexicographically. Suppose $`j`$ have been treated. Their actual rows are now constants valid for their respective prescribed answers. Write $`E`$ for the event that all those $`j`$ computations have the prescribed answers and $`p`$ for its probability under independent uniform bits in the rest of the raw array. Start with $`p=1`$. Maintain $`p\ge4^{-j}`$.

Let $`y`$ of length $`t`$ be next. For a sign $`b`$ and an entire candidate row $`w`$ valid for $`b`$, write

```math
q(b,w)=\Pr_U[E\cap\{A_y=b\}\mid W_y=w]
```

where $`W_y`$ is the next row and the uniform sampling is now only of future bits. Previous computations are evaluated afresh with $`w`$ in place.

At least one $`b`$ has $`\Pr_U[E\cap\{A_y=b\}]\ge p/2`$ **before** fixing this row. For that sign use (1) for the joint event with the future fixed and then average over the uniform future. This gives

```math
\mathbb E_{w\sim D_b^*}q(b,w)\ge 3p/8-2\delta_t.
```

Hence some valid pair has at least this value. This argument covers machines reading their own rows and any dependence through direct answers.

Enumerate both signs and all valid rows. For each, let $`\widehat q`$ be the exact fraction of seeds in Section 3 below passing the joint test. Take a maximizer of $`\widehat q`$, breaking ties in fixed binary order, and permanently store the resulting sign and row. For **each** pair $`|\widehat q-q|\le\eta_t`$ by the second estimate. This is a deterministic inequality and no union bound over candidates is needed. The new probability is at least

```math
3p/8-2\delta_t-2\eta_t\ge p/4\ge 4^{-(j+1)}.
```

Indeed $`j+1<2^{t+1}`$, so $`2\delta_t+2\eta_t\le4^{-j}/8`$ above the cutoff. This completes the induction.

Every row is eventually fixed and is valid for the chosen sign. For any particular computation, all its possible queries and the recursive dependencies of the direct queries form a finite set. Once all raw rows involved are fixed and the computation has been included, a wrong prescribed sign would make the maintained probability zero. Thus the signs give the actual answers in the resulting oracle. The padding and the quantum reader now prove the two equalities as in Sections 1 and 6 of the proof.

## 3. Computing a score without building the circuit

Put $`h=2^t+2`$. Inject all strings of length at most $`2^t`$ into the field of $`2^h`$ elements, using their bits preceded by a one and padded on the left with zeros in a binary basis. A basis and multiplication rule can be fixed deterministically by finding the first monic irreducible polynomial of degree $`h`$ over the two-element field. Enumeration and trial division by monic polynomials of degrees up to $`\lfloor h/2\rfloor`$ take polynomial space in $`h`$.

A seed consists of $`k_t`$ field coefficients. Evaluate the resulting polynomial of degree less than $`k_t`$ at the address and use its first binary coordinate. Under uniform coefficients the values on any at most $`k_t`$ distinct points are independent uniform field elements by Vandermonde interpolation, giving the required bit distribution. Use this rule only at still-free raw addresses. Use the stored values for earlier rows, the candidate for the present row, and the given oracle definitions for all other strings. Repeated lookups agree.

Enumerate all seeds, simulate each required deterministic computation, and count seeds passing their conjunction. The denominator $`2^{hk_t}`$ is common to every candidate at this step. Seed and counter use $`O(hk_t+1)`$ bits. For a direct lookup enumerate the bounded nondeterministic paths, recursively answering strictly shorter queries. The simulation and the stack take $`2^{O(t)}`$ space, since even the original computation is time bounded by $`2^t`$, and direct clocks shrink at least by a square root of query length. Field arithmetic and evaluating a polynomial by successive multiplication also fit the space bound. The transcript circuit served to justify the error estimate. The algorithm never stores that circuit.

## 4. Space for deciding a single address

There are $`2^{m_t+5t+1}`$ raw bits per row at parameter $`t`$ and $`2^t`$ rows. All stored rows through parameter $`t`$ take $`O(2^{m_t+6t+1})`$ bits by geometric summation. The current and best candidates can each be kept as a single row. Validity can be checked by looping over the copies and coordinate pairs with signed integer counters. Counting seeds, testing candidates, earlier labels and all simulation work together fit $`O(2^{n_t})`$ space.

For a raw address of length $`n=n_t`$, regenerate the sequence only up to its row. For an actual direct address of length $`n`$, enumerate the underlying paths with queries of length at most $`\sqrt n`$ and run the same decider recursively. The polynomial bookkeeping and the decreasing stack preserve the $`O(2^n)`$ bound. Unused addresses are recognized directly. No efficiency in time is asserted.

For the last assertion of the strengthening, choose an integer $`a>1/\alpha`$ and require an additional suffix of $`t^a`$ zeros on each raw address **from the start of the construction**. The earlier arguments still apply. The test circuits keep the same bounds because the machine clocks are the same and checking a fixed address format uses no oracle input. The rows have the same numbers of bits and the reader writes only polynomially many query bits. Work space for generating a row is $`2^{O(t\ell_t)}`$, with $`n\ge t^a`$, so the exponent is $`o(n^\alpha)`$. The direct-address recursion again preserves the claimed bound.

## Bounded independence references

* P. Harsha and S. Srinivasan, [On Polynomial Approximations to AC⁰](https://arxiv.org/abs/1604.08121), Theorem 13 and Corollary 14.
* M. Braverman, [Poly-logarithmic independence fools AC⁰ circuits](https://www.cs.utoronto.ca/~mbraverm/Papers/FoolAC0v7.pdf), Main Theorem. Its explicit quadratic depth dependence also suffices with the wider choice $`m_t=2Ct\ell_t^2`$ by taking its auxiliary parameter $`2^{Kt}`$ for a sufficiently large fixed $`K`$.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
