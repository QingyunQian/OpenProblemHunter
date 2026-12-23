# Two forced Weyl shells and a split prime-power obstruction

For [PC-90428](https://github.com/OpenRSI-Foundation/physics-commons/issues/3514) set $`Q=q^2`$. Any example requires

* $`q\ge3163`$ with a prime factor at least 23, and $`n>2+100q^4`$ (using cited computer-assisted arithmetic exclusions),
* $`k=4(n-2)/q^4`$ a positive multiple of 4, of 8 for even $`q`$. Two different primes $`p,t`$ dividing $`q`$ must satisfy

```math
(p^{v_p(q)}t^{v_t(q)})^2\mid k+8 .
```

In particular if $`q`$ has two distinct prime factors in total, $`n\ge2+(q^2-8)q^4/4`$, strengthened for odd $`q`$ by replacing $`q^2-8`$ with $`4q^2-8`$. The divisibility proof is independent of external computations. Existence in general remains open.

## Quantum reduction

Let $`A_j`$ be the sum of conjugations by the weight-$`j`$ Weyls. Purity and equality imply that $`P,A_1(P),A_2(P)`$ are nonzero mutually orthogonal projections summing to identity. Indeed $`n\le2`$ is impossible by volume. On a Weyl of weight $`x`$, the eigenvalue of $`A_j`$ is

```math
[z^j](1+(Q-1)z)^{n-x}(1-z)^x.
```

The full single-site conjugation character sum on a nonidentity Weyl vanishes, since at least one geometric sum has ratio different from one even if its order is a proper divisor of $`q`$. Removing the identity term leaves $`-1`$. This avoids any field assumption.

Write $`V=V_2(n,q)`$. Summing the first three coefficients gives

```math
L(x)=V+\tfrac12 Q^2(x^2-Sx),\qquad S=3+2(n-2)(Q-1)/Q.
```

Expanding $`P`$ in Weyls, every positive occupied weight is a root since the sum of projections is identity. Each of the three projections lies in the linear span of the weight components of $`P`$, one vector per occupied weight. Independence forces **two distinct positive integer roots** $`r_1<r_2`$ in addition to the scalar component. Compare the general quantum Lloyd approach in [Li and Xing, Theorem 7](https://arxiv.org/pdf/0907.0049).

## Arithmetic

$`V\mid q^n`$ implies $`r_1r_2=2V/Q^2`$ has prime support contained in that of $`2Q`$. With $`\delta=r_2-r_1`$,

```math
Q(\delta^2-1)=2S-6,\quad \delta^2-1=k(Q-1),\quad 4r_1=Q(\delta^2-1)-2\delta+6.
```

Coprimality of $`Q^2,Q-1`$ gives integral $`k>0`$. Now $`S=3+kQ(Q-1)/2`$ is odd since $`Q`$ is a square. Thus $`\delta`$ is odd, implying $`8\mid k`$ for even $`q`$ while $`4\mid k`$ for odd $`q`$ by integral $`n`$. Any common prime of the roots is odd, divides $`Q`$ and by the sum divides 3. If 3 divides $`Q`$, then $`S\equiv3\bmod9`$, so the gcd divides 3.

We have

```math
4r_1r_2=8+k(Q-1)(3Q-1)+k^2Q^2(Q-1)^2/4\equiv8+k\pmod Q.
```

Both roots exceed $`2(k+8)`$ by the formula for $`r_1`$, using $`\delta\le k(Q-1)`$ and $`Q\ge36`$. If for one root every valuation at primes of $`q`$ were at most its valuation in $`Q`$, the part supported on those primes would divide $`k+8`$ by the congruence. The remaining factor is at most two since for odd $`q`$ the volume is odd. Contradiction. Thus each root has a prime of $`q`$ with valuation exceeding its valuation in $`Q`$. These primes differ by the gcd bound, and their full powers in $`Q`$ divide $`k+8`$.

## Range obtained from published arithmetic tests

Apply [Sambale, preprint, pp. 12–13](https://hexagonmath.org/pdf/2612.01648v1) with the paper's alphabet equal to **Q**. We have the sphere divisibility $`V\mid Q^n`$, integer length and Lloyd roots, its (2.3), and the small-gap estimate $`\delta^2<6r_1/Q`$ (substitute the formula above and use $`\delta\ge2,Q\ge36`$). Theorem 18 exhausts the smooth pairs in this range through $`10^7`$, with the surviving candidates failing length integrality. The enumeration preceding Theorem 19 applies also to our coprime pair after dividing by the gcd of 1 or 3, when all primes are at most 19. Again the candidates fail length integrality. Theorem 20 uses just Lloyd and sphere packing for $`k\le400`$. These are external computational inputs, not rerun here. We invoke no integrality of the classical distance distribution.

Run **python3 -IB check.py** for exact diagnostics of the character fibers, polynomial and divisibility identities. No finite scan is used to infer the universal statements.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
