# Comparing deletion in one copy with a parity restriction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We use the [notation of the theorem](proof.md). When $m=1$ the change deletes a single check direction. When the whole block is observed, the entropy comparisons in (4) before estimating the two scalar entropies are equalities for one test. Thus the loss on deletion in one copy is
$$
                  H(U\mid C)-[1-H(W\mid \pi W)] .
$$
For coarser records a positive value of this expression just means that this one-copy bound fails to certify an improvement. The distinction matters in the first example below.

## Binary calculation

For odd $w$ let $h,q_0$ be the conditional entropy and mean squared posterior sign of a fair input bit observed through $w$ independent binary symmetric channels of crossover $u$. For $0\le j\le(w-1)/2$ put
$$
      a_j=u^j(1-u)^{w-j},\qquad b_j=u^{w-j}(1-u)^j.
$$
Pairing strings with their complements gives
$$
 h=\sum_j\binom wj (a_j+b_j)h_2(b_j/(a_j+b_j)),\qquad
 q_0=\sum_j\binom wj (a_j-b_j)^2/(a_j+b_j).
$$
Equivalently observe an iid error string modulo complementation and predict its first bit. For a single syndrome bit with bias $c$, the affinity against translation is $\sqrt{1-c^2}$ and the deficit is $f(c)=1-h_2((1-c)/2)$.

**A local comparison inside the current depolarizing interval.** Take $p=0.16556$, $u=2p/3$, $\lambda=1-4p/3$, $w=27$, $c=\lambda^w$. Suppose $X^{\otimes w}$ is a stabilizer on the region and the bit-flip projection of every stabilizer there is either zero or all ones. Other phase components may occur. Use $U$ the bit-flip error at the first site, $C$ the bit-flip string modulo complementation and $J$ just the stated X check. These are valid observations. Then
$$
 h-f(c)>1.21\cdot10^{-9},\qquad
 q_0-\sqrt{1-c^2}>3.38\cdot10^{-9}.
$$
The first inequality prevents a one-copy improvement from these records alone. The second certifies a many-copy improvement. We make no claim that larger records would fail in one copy. This test gives an unconditional gap from $G(P)$ for a positive density of such disjoint regions. A conclusion of nonattainment of hashing at this specific $p$ would additionally require $G(P)=0$, unknown here.

## Full-record comparisons

**GHZ stabilizer.** Take depolarizing $p=0.186693$, $w=39$, $u,\lambda,c$ as above with this $p,w$. Use the stabilizer state with one all-X row and all even Z words. Remove the direction of the X row, equivalently take the functional given by the Z word on the first site. The coset is exactly the syndrome because the stabilizer is maximal. It records the bit-flip string up to complementation and the parity of the phase bits.

Given the bit-flip string, the phase parity is fair if there was a bit flip anywhere (at such a site the two error possibilities have equal mass). Otherwise its bias is $c/a$, with $a=(1-u)^w$. Write $b=u^w$, $s=a+b$. The complement pair of constant strings has mass $s$, with parity bias $c/s$. All other pairs have fair parity. Hence
$$
 B=1-s+\sqrt{s^2-c^2},\qquad
 q=q_0-\frac{(a-b)^2}{s}+\frac12\sum_{\pm}
                    \frac{(a\pm c-b)^2}{s\pm c}.
$$
Indeed the extra parity record only splits the constant pair, into the two posterior pairs of masses $(a\pm c)/2,b/2$. The entropy $H(U\mid C)$ is $h-a f(c/a)+s f(c/s)$ by the chain rule, and the syndrome deficit increment is $s f(c/s)$. Therefore the exact one-copy loss and the parity test satisfy
$$
                 h-a f(c/a)>1.02\cdot10^{-11},\qquad
                 q-B>1.64\cdot10^{-11}.
$$
The original state has zero coherent information. Deleting the X direction in one copy gives negative coherent information, whereas the parity restriction on sufficiently many copies gives positive coherent information. This example is above the known upper endpoint for the depolarizing transition. Positive coherent information is weaker than beating positive hashing.

**Independent bit and phase errors.** Let the bit error have probability $u=0.015$ and the phase error probability $(1-0.437)/2$. Take the single check XXX. Here $w=3$, $c=0.437^3$. The coset gives the bit string up to complementation and all phases. By independence the phases give no information about the orientation. Thus the binary calculation is exact, with $q=q_0$ and $B=\sqrt{1-c^2}$. The hashing rate exceeds $0.03$, the one-copy loss exceeds $0.0000167$ bits, and $q-B>0.000855$. Taking $m=762$ in (3) gives an improvement exceeding $0.000011$ bits per physical qubit over the independent three-site blocks. Those original blocks already beat hashing, so this example does not identify an additional attainable law.

## Certification

The [script](parity_check.py) uses exact rational arithmetic. To enclose $\ln(x)$ it reduces to $1\le x\le 2$ by powers of two and uses the first 34 terms of $2\operatorname{atanh}((x-1)/(x+1))$. The omitted terms are bounded by a geometric tail beginning at the first omitted denominator. The script includes the error of flooring each term, encloses $\ln 2$ the same way and bounds square roots by integer square root. The [output](parity_check.txt) reports intervals with denominators $10^{18}$. The sufficient copy counts use $(1+x)^m\ge1+mx$ in (3) and need not be optimal. These are mathematical existence bounds. No large replicated circuit was simulated.
