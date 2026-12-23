# A strict quenched entropy gain for every finite q by tilting alternate Haar layers

Milestone 2 for every integer $`q\ge2`$ in the specified open brickwork circuit.

Write $`a=2q/(q^2+1)`$. There are explicit $`c_q>0`$ and $`C_q<\infty`$ such that $`\mathbb E[(Z_2(t)/a^t)^{1/2}]\le C_q e^{-c_q t}`$. This gives a strict increase over $`-\ln a`$ in the liminf of the mean entropy per layer and an exponential lower-tail estimate.

## Local law and a change of measure

Work on all integer cuts, using finite cones. At finite depth a cut purity is consistently defined by taking a sufficiently large finite chain with the given product input. Gates outside its backward cone cancel in the swap expectation. Every estimate below involves only finitely many coordinates at a time. At the central cut this gives the law in the question even at $`L=2t`$.

Let $`p_i`$ denote the purity to one side of cut $`i`$. Only a gate on that bond can change it in a given layer. Conditional on the preceding state the Haar mean of the new value is

```math
\frac a2(p_{i-1}+p_{i+1}).
```

Indeed the cut swap on two copies has a single-site swap on the gate pair, tensored with the swaps strictly on its chosen side. The two-copy Haar twirl projects the pair operator onto the span of identity and total swap. Its trace and trace against total swap are both $`q^3`$, giving coefficients $`q/(q^2+1)`$ by solving the two trace equations. Under the identity gate the value stays $`p_i`$.

Set $`d=q^2`$. Let $`V`$ be the real span on $`U(d)`$ of 1 and the real and imaginary parts of all monomials with two matrix entries and two conjugate entries. For an orthonormal basis in real Haar $`L^2`$, put

```math
K(U)=\sum_j f_j(I) f_j(U),\qquad M=2+2d^8 .
```

These continuous functions are determined everywhere by their classes. Translation invariance of the space gives $`\sum f_j(U)^2=\dim V`$ by integration. Hence $`|1-K|\le M`$, $`\int K=1`$ and $`\int K f=f(I)`$ on $`V`$. For $`0<\lambda M\le1/2`$ the density

```math
D=1+\lambda(1-K)
```

is positive, integrates to one, and satisfies $`\int D^{-1}\le\exp(2\lambda^2 M^2)`$ by expanding $`1/(1+x)=1-x+x^2/(1+x)`$. The cut purity as a function of its gate lies in $`V`$ for any preceding state. Its new mean is therefore $`(1+\lambda)`$ times the Haar mean minus $`\lambda p_i`$.

## Why two layers suffice

Group layers in pairs ending on the even cuts. If needed first apply one unmodified even layer. Use coordinate $`x=i/2`$ on even cuts and divide each purity by $`a^{\text{elapsed layers}}`$ to get $`F(x)`$. Within each pair, the odd layer is Haar and the even layer uses the new independent laws in a fixed corridor and Haar elsewhere. Put $`\lambda_x=\lambda`$ inside and zero outside. Conditional on the initial state of the pair, the expectation of the final vector is **exactly** $`TF`$ with

```math
(Tf)(x)=(1+\lambda_x)\,[f(x-1)+2f(x)+f(x+1)]/4-\lambda_x a^{-2} f(x).
```

The subtraction uses the original value since the odd layer leaves this cut unchanged. Take $`\lambda\le a^2/4`$. Then $`T`$ is nonnegative with row sums $`1-b\lambda_x`$, $`b=a^{-2}-1>0`$. It is reversible for $`\pi(x)=(1+\lambda_x)^{-1}`$. After dividing each row by its sum the resulting walk has jumps bounded by one and zero conditional mean. These facts require no independence of purities.

## Block contraction with explicit choices

Take an integer $`m\ge1`$, $`B=m^2`$ pairs and bins $`I_j=[jm,(j+1)m)\cap\mathbb Z`$. To estimate the final mass in $`I_j`$, tilt precisely the 41 bins from $`j-20`$ to $`j+20`$ for this block. Choose

```math
\lambda=(20 M m^{3/2})^{-1},\qquad b\lambda B\ge40,\qquad \lambda\le a^2/4 .
```

Such an integer exists for each fixed $`q`$. Call the original and changed conditional laws $`P,Q`$. For $`Y_j=\sum_{x\in I_j} F(x)`$ at block end, Cauchy–Schwarz gives

```math
\mathbb E_P\sqrt{Y_j}\le \exp(41mB\lambda^2 M^2)\sqrt{\mathbb E_Q Y_j}\le 2\sqrt{\mathbb E_Q Y_j}.
```

Indeed the second moment under $`Q`$ of the reverse likelihood ratio is the product of $`41mB`$ inverse-density integrals. Here and below condition on the entire past at block start.

For $`y\in I_k`$ write $`r=|k-j|`$. Reversibility bounds the column sum $`\sum_{x\in I_j} T^B(x,y)`$ by twice the probability mass of the killed walk from $`y`$ reaching $`I_j`$ at step $`B`$. Its law is the normalized walk weighted by the product of row sums before each step.

* If $`r\le8`$, exiting the corridor requires maximal displacement at least $`12m`$. By the two-sided maximal Azuma bound this has probability at most $`2e^{-72}`$. Paths staying inside have weight at most $`e^{-40}`$.
* If $`r\ge9`$, reaching the target requires displacement at least $`(r-1)m`$, giving probability at most $`2e^{-(r-1)^2/2}`$ even with killing ignored.

For clarity the maximal bound follows by applying the exponential supermartingale with compensator $`\theta^2/2`$ per bounded mean-zero step at first passage and optimizing in $`\theta`$, then considering both signs. Thus put $`C_r=2(e^{-40}+2e^{-72})`$ in the first range and $`C_r=4e^{-(r-1)^2/2}`$ in the second. Iterating the conditional pair identity and taking square roots yields

```math
\mathbb E_P\sqrt{Y_j}\le 2\sum_k \sqrt{C_{|j-k|}}\,\sqrt{Y_k^{\rm start}} .
```

Each target uses its own auxiliary law. This inequality is under the original law for every $`j`$. The sum of coefficients is less than $`1/2`$: a bound is

```math
2\left(17\sqrt6\,e^{-20}+4e^{-16}/(1-e^{-4})\right).
```


## Entropy

Leave $`s=t\bmod(2B)`$ initial layers unchanged. At this time each bin has mass at most $`m a^{-2B}`$ by purity at most one. Iterating the last estimate after unconditioning, taking the supremum of the **expectations** of square roots of bin masses, gives

```math
\mathbb E\sqrt{Z_2(t)/a^t}\le\sqrt m\,a^{-B}\,2^{-\lfloor t/(2B)\rfloor}.
```

Take $`c_q=\ln(2)/(2B)`$ and $`C_q=2\sqrt m\,a^{-B}`$. Jensen now gives $`\mathbb E S_2(t)\ge(-\ln a+2c_q)t-2\ln C_q`$. Markov yields $`\Pr[S_2(t)\le(-\ln a+c_q)t]\le C_q e^{-c_qt/2}`$. Both apply at every fixed finite $`q`$.

## Context and sources

The Haar mean update is the familiar two-copy calculation. The fractional moment strategy draws on Lacoin's polymer change of measure. Here the gate weights need not form a polymer environment. The new step is a bounded signed perturbation of Haar whose subtraction of the old purity is absorbed by the two-layer return probability. No previous Commons solution was located.

[Proposal #5286](https://github.com/OpenRSI-Foundation/physics-commons/issues/5286) · [arXiv 1804.09737](https://arxiv.org/abs/1804.09737) · [arXiv 1705.08975](https://arxiv.org/abs/1705.08975) · [arXiv 0901.0699](https://arxiv.org/abs/0901.0699)
