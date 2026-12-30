# A fixed physical frequency suffices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In the [fixed-variance theorem](compile.md) one can restrict the physical nonlinear gates to
$$
       \exp(i u\cos q),\qquad \exp(i u\sin q),\qquad |u|\le1 .
$$
In particular a frequency growing with block size and the subpolynomial calibration of [the direct construction](gates.md) are optional. We still allow calibrated real controls, including small strengths. This section gives a separate implementation of the nonlinear step. The Gaussian gates, the noise after each elementary layer and the energy criterion are unchanged.

## 1. A small but fixed logical frequency

Let $B\ge1$ bound the input root mean square of $Q$ for the step, uniformly for the actual family of inputs under consideration. Given a fixed $0<b\le1/(2B)$, the target is $\exp(i t f(bQ))$ for $f=\cos$ or $\sin$ and fixed real $t$. Take $n$ sufficiently large that $G=b/s\ge1$.

Run a full neutral cycle, gain rounds with total gain $G$ and another full neutral cycle. At the potential the scaled logical variables are $(G(Q+\xi),P/G)$, where
$$
      {\mathbb E}\xi^2=O\!\left(\frac{\nu(1+\log n)}{ns^2}\right).
$$
Indeed each independent retained position kick divided by the gain so far has variance at most its original variance. The last neutral cycle gives exactly the same centered relative law as [Section 2 of the gate proof](gates.md). Apply
$$
           \prod_i\exp\!\left(\frac{i t}{n}e^{v_n/2} f(q_i)\right)
$$
and its noisy output layer as prescribed. Run a full neutral cycle before inverse gain rounds of total gain $1/G$, then finish with a neutral cycle. Each gain sequence has $O(1+\log n)$ rounds and uses only the bounded elementary gains of [the syndrome circuit](channels.md).

The resulting logical channel, after tracing relative modes, is the following mixture.

1. Add $\xi$ in position.
2. Apply a phase with exponent $t$ times the real or imaginary part of $e^{ibQ}Z$ where $Z=e^{v_n/2}\sum_i e^{ir_i}/n$.
3. Add independent position noise of variance $O(\nu(1+\log n)/(ns^2))$.

This follows by conjugating through the two reciprocal gains. Every kick after the potential has remaining position multiplier at most one. No momentum kick is introduced by the gain circuits on a retained coordinate. The relative variables in the diagonal potential factor from its input after the neutral cycle, and subsequent removal of relative modes is a trace-preserving operation on them. The Gaussian estimate in the gate proof with physical frequency one gives $\mathbb E Z=1$ and $\mathbb E|Z-1|^2=O((1+\log n)/\sqrt n)$. In fact $|Z|\le e^{v_n/2}$ is uniformly bounded at fixed variance, since the neutral-cycle variance $v_n$ is. This proves convergence in trace distance with reference on uniformly bounded-second-moment inputs. The derivative of the random exponent in the original $Q$ coordinate is bounded by $|tb|e^{v_n/2}$. Thus persistent momentum moments stay bounded for every fixed list of these gates. The position changes only by the small independent kicks.

Throughout amplification, the sum contribution to each physical position has root mean square at most $b(B+o(1))$. The contribution decreases on the inverse gain up to small kicks. Before the potential the collective momentum is contracted. After the potential the inverse gain can amplify its added derivative by at most $G$ from the scaled frame, giving at most $G|t|s e^{v_n/2}=|tb|e^{v_n/2}$ in logical units. The physical site derivative is bounded by $|t|e^{v_n/2}/n$. All constants depending on $t,b$ are fixed before taking the tail in $n$. Long gains begin with a complete neutral cycle. By the relative-mode bound and partial-cycle estimate in [the channel proof](channels.md) this gives the same fixed-variance physical energy conclusion. The strengths $|t|e^{v_n/2}/n$ are below one on this tail.

## 2. Removing the restriction on the logical frequency

Fix a compiled finite program from [the universal synthesis](compile.md), before selecting $n$. Each desired one-mode phase has exponent $F(x)=t\cos(\omega x+\phi)$. Given an arbitrarily small $\beta>0$, it can be approximated on any fixed compact position interval by a real trigonometric polynomial with all positive frequencies at most $\beta$. First approximate $F$ by a real polynomial $p$ of degree $d$ on a slightly larger interval, for instance using its Taylor series. Then
$$
                    p\big(\sin(hx)/h\big)\longrightarrow p(x)
$$
uniformly on the interval as $h\downarrow0$. Choose a fixed sufficiently small $h>0$ with $dh\le\beta$. Expanding the powers gives only a scalar and sines and cosines with frequencies $jh$, $1\le j\le d$. The scalar is a global phase. Exponentiation of the sum is exactly the product of the phases since they commute. The coefficients can be very large but are fixed independently of $n$.

Here are the choices needed to keep the energy ceiling uniform at fixed variance.

* Replace the nonlinear steps in program order. Before the next replacement there is a finite uniform bound $B_0\ge1$ on the root mean square of $Q$ for the already specified noisy prefix for all sufficiently large $n$. There is also such a bound for the original ideal prefix. This follows initially from preparation and subsequently from Section 1 and the unchanged gates. Take a common bound.
* On the original ideal prefix, approximating the exponent to accuracy $\tau$ on $[-R,R]$ changes a purified output vector by at most $\tau+2B_0/R$. This follows by splitting with the position spectral projector and using the second moment on the tail. Use $R$ large and $\tau$ small for the desired step accuracy.
* Choose $\beta\le1/(4B_0)$ and construct the finite product above. Over that whole product position changes only by kicks of vanishing total variance for this fixed product. Thus for sufficiently large $n$ the input root mean square at every substep is at most $2B_0$. Each substep meets Section 1 with $B=2B_0$. The resulting momentum bound may be large but is finite independently of $n$. It is available for the next replacement, even after a Fourier gate.

The choices depend only on finitely many previous bounds, with no circular condition on the coefficients of the current approximation. For the channel comparison first replace the noisy modified circuit by the ideal modified circuit on the unprojected mixed starting blocks, then compare the two ideal circuits using the original ideal prefixes, and finally use the cutoff and synthesis estimates in [the main proof](compile.md). The three errors can each be budgeted separately. This gives the identical threshold conclusion with a fixed physical nonlinear frequency. It does not give a small overhead bound or tolerance to arbitrary miscalibration.

## 3. An optional polynomial physical convergence rate

Use the fixed-frequency implementation throughout. In this variant replace the original scale in both the code and all circuits by
$$
                s=\left(\frac{1+\log n}{n}\right)^{1/4}.
$$
For every **fixed** compiled oscillator program of the preceding two sections the physical implementation error is
$$
                         O_{\rm program}\big(((1+\log n)/n)^{1/4}\big)
$$
in trace distance with reference. This concerns the noisy versus ideal version of the same program. It does not include the error of approximating a target qubit circuit by that program.

Here is a check of the estimates under the substitution. The two preparation gains $\sqrt n\,s$ and $\sqrt n$ and the gains $b/s$ have logarithm $O(\log n)$. In the data momentum readout the largest temporary collective momentum has root mean square $O(1/s)+O_{\rm program}(1)$, contributing $O(1/(ns^4))+O_{\rm program}(1/(ns^2))$ to the site second moment. Both vanish. The resource and the other site bounds continue to hold by $s\to0$ and $ns^2\to\infty$. Position noise from any $O(1+\log n)$ waiting or gain schedule in this variant, measured back in the logical frame, has variance $O((1+\log n)/(ns^2))=O(s^2)$. Resource momentum and measurement noise have variance $O(s^2)$ as well.

For the fixed-frequency potential one can use a sharper second moment. The sum of all entries of $V$ is zero since the sum direction is in its kernel. In the formula for $\mathbb E|Z-1|^2$ subtract the linear term $V_{ij}$ from each exponential difference. The remainder is bounded by $e^{v_n} V_{ij}^2/2$. The eigenvalues of $V$ at neutral ages $j$ are $1/2+2\nu+5j\nu$, with at most $n/2^j$ entries of age at least $j$ and a zero in the sum direction. Thus $\|V\|_{\rm F}^2=O(n)$ by summing $(1+j)^2 2^{-j}$. The mean square is $O(1/n)$. Taking square roots of the bounds above gives the rate. The rapidly oscillating physical potential of the original direct variant is never invoked at this faster scaling.
