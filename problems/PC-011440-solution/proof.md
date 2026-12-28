# A single source of shared randomness for the red-triangle state

**Yes.** The trace-normalized decimal matrix in the question is Bell local for all finite-outcome POVMs on both sides. The calculation below also gives an open neighborhood of locality within trace one.

The [extended certificate](robustness.md) increases the guaranteed radius to 0.000315854643 and gives matching bounds on the capabilities of the convex decomposition method.

## 1. Local states available for the decomposition

Use two recent results, with the following normalizations.

* By Marseille Team Maths, Theorem 1.1, the real order-three Grothendieck constant is at most $`1.4452157418528`$. The ratio defining it uses real scalar-product assignments by unit vectors in three dimensions in the numerator and two independent lists of signs in the denominator.
* By Zhang, Zang, Bai and Chen, Eq. (2) and its proof, the two-qubit Werner state $`v|\psi^-\rangle\langle\psi^-|+(1-v)I_4/4`$ is local under arbitrary finite-outcome POVMs on **both** sides for $`v\le 1/K_G(3)`$. Here $`|\psi^-\rangle=(|01\rangle-|10\rangle)/\sqrt{2}`$. This two-sided lifting theorem is important even for a measurement with just three outcomes.

Use $`v=6919/10000`$. Multiplying the displayed upper bound by $`v`$ gives strictly less than one. Hence for every qubit unitary $`V`$ the state

```math
W_V=v(V\otimes I_2)|\Phi^+\rangle\langle\Phi^+|(V^\dagger\otimes I_2)+(1-v)I_4/4,\qquad
|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2
```

is local. Indeed a unitary on the second qubit takes the singlet to this standard Bell vector, and both local unitaries can be absorbed into the measurement labels. Only one copy is used.

## 2. A certificate keeping every entry of the estimate

Write $`T`$ for the Hermitian input before normalization, $`\rho=T/\operatorname{tr}T`$, and take

```math
(a,b,c,d)=(91951,-1577,3035,-5179)/100000,\quad
U=\begin{pmatrix}a+id&c+ib\\-c+ib&a-id\end{pmatrix}.
```

Put $`q=a^2+b^2+c^2+d^2`$ and $`w=(a+id,c+ib,-c+ib,a-id)^t`$. Then $`0<q<1`$, $`UU^\dagger=qI_2`$, and $`V=U/\sqrt q`$ is unitary. With the row ordering $`00,01,10,11`$, the vector $`w/\sqrt{2q}`$ is exactly $`(V\otimes I_2)|\Phi^+\rangle`$.

Consider the rational-complex matrix

```math
R=\rho-\frac v2 ww^\dagger-\frac{1-v}{4}q I_4=\rho-q W_V.
```

Its trace is $`1-q`$. For partial transpose on the second qubit put $`(R^\Gamma)_{ij,kl}=R_{il,kj}`$. Both

```math
R-10^{-4}I_4,\quad R^\Gamma-10^{-4}I_4
```

are positive definite. Here are details for verifying these small exact inequalities. For each of the two displayed matrices $`B`$, the determinants of its leading principal submatrices of orders $`1,2,3,4`$ respectively exceed

```math
10^{-2},\quad 10^{-4},\quad 10^{-6},\quad 10^{-9}.
```

One can check them just by summing $`\operatorname{sgn}(\pi)\prod_{j=1}^k B_{j,\pi(j)}`$ over $`S_k`$. The accompanying [rational checker](verify.py) provides all input digits, the trace division, the two matrices and the determinant checks. Sylvester's criterion gives the claim.

By the two-qubit PPT criterion of the Horodeckis, $`\sigma=R/(1-q)`$ is separable. Thus the **density matrix itself** is

```math
\rho=qW_V+(1-q)\sigma.
```

In particular the one-site biases in the data are included. No symmetry assumption or replacement of the estimate by its nominal target is needed.

## 3. One setting-independent probability measure

For any finite lists of POVMs, a shared coin of bias $`q`$ selects the model for $`W_V`$ or a product-state decomposition of $`\sigma`$. In the latter branch the shared variable samples a product component and each side uses its local Born probabilities. Both branches give products of conditional response probabilities, and mixing them gives the requested trace by linearity.

For clarity, even if a locality theorem is phrased separately for each pair of finite lists, we can pass to a common model. Index each side by all its POVMs with finite ordered outcome sets. Let $`\Omega`$ be the product of all their outcome sets, one coordinate per whole local POVM on either side. This is compact Hausdorff with the product topology. In the weak-star compact space of probability measures on $`\Omega`$ impose for each $`x,y,a,b`$ the closed constraint

```math
\mu\{\omega:\omega_x^A=a,\ \omega_y^B=b\}=\operatorname{tr}\rho(M(a|x)\otimes N(b|y)).
```

The cylinder indicators are continuous. Every finite set of constraints is feasible because the finite local model above may sample a whole outcome table conditionally independently given the hidden variable, fixing unused entries arbitrarily. Compactness gives a single measure satisfying all constraints. Each side returns the corresponding coordinate, so the law of the table does not depend on the selected settings.

Finally, any Hermitian trace-zero change $`E`$ with $`\|E\|_F\le10^{-4}`$ can be put into $`R`$ alone. The operator norms of $`E`$ and $`E^\Gamma`$ are bounded by this same Frobenius norm. Both positivity tests thus still hold for $`R+E`$. This is a deterministic robustness statement for a mathematical state, without an assumption on experimental confidence regions.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
