# PC-15007 · Full support of the powers of the bifurcation current

**Theorem.** Under the hypotheses of the question, for $`1\le k\le q`$,

```math
\operatorname{supp}(dd^c\chi)^k=\mathrm{Bif}.
```


We prove a rigidity statement for equality in the Jensen inequality for $`\chi`$. The argument uses a forward and a backward boundary point. Their laws need not be the same.

## 1. Local conventions and random matrix facts

Work on a closed coordinate ball $`K`$ contained in a slightly larger coordinate ball, and use local determinant-one lifts. Any sign ambiguity disappears in norms, absolute determinants and squared traces. Put

```math
\sigma_\lambda(g,x)=\log\|\rho_\lambda(g)\hat x\|,\qquad
d(x,y)=|\det(\hat x,\hat y)|,\qquad
\ell_\lambda(g)=\log\operatorname{spr}(\rho_\lambda(g)),
```

with unit vector representatives, chordal distance and spectral radius, respectively. In particular $`\ell\ge0`$.

Use either step law $`\mu`$ or $`\check\mu`$ (the law of the inverse). Both satisfy the assumptions, and the Lyapunov exponents are identical by reversal of independent steps and equality of the two operator norms in determinant one. The following inputs are from the classical random matrix theory used in [Deroin–Dujardin, Sections 2–3](https://arxiv.org/pdf/1011.1365), abbreviated DD. At every parameter the exponent is positive, there is a unique stationary probability $`\nu_\lambda`$ on the projective line for the chosen law, and it is nonatomic. The exponent is continuous and psh. The exponential word-length assumption gives the uniform moment bounds on compact sets used below. We include details of the estimates and the order of the products.

For products $`M_n=\rho_\lambda(g_1\cdots g_n)`$, fixed $`\lambda`$ and unit $`\hat v`$, the following bound holds with constants uniform on $`K`$ and in $`v`$:

```math
\Pr\left(\left|n^{-1}\log\|M_n\hat v\|-\chi(\lambda)\right|>\epsilon\right)
\le C_\epsilon e^{-c_\epsilon n}.
\tag{1}
```

Indeed the expected log growth divided by the length converges uniformly by the stationary formula. To see uniformity, take converging parameters, varying initial lines and lengths going to infinity. The averages of the successive laws of the line for the left walk have only stationary subsequential limits at the limiting parameter, by telescoping and continuity. The one-step expected log expansion is continuous on the compact product by the word-length moment. Integrating it against these averages proves the assertion by uniqueness. Now take a fixed long block so conditional means per step are within $`\epsilon/3`$ of the exponent from every starting line. Conditional exponential moments of the centered block increments at small real $`u`$ are bounded by $`1+C u^2`$, by the step moment. Iteration and Chernoff prove (1), including a possible shorter last block. This proof is for the order of application of independent letters, with the same finite-length law as the written product. Using two coordinate lines gives the corresponding operator norm estimate.

Here are two consequences, for each of the two laws.

1. There are constants $`C,\alpha>0`$ on $`K`$ such that $`\nu_\lambda(B(y,r))\le C r^\alpha`$ for any $`y`$. For $`r`$ small use $`m=\lfloor\beta\log(1/r)\rfloor`$ steps, with $`\beta>0`$ sufficiently small. Except on a set of probability $`O(e^{-cm})`$, $`\|M_m\hat v\|`$ and $`\|M_m^{-1}\hat y\|`$ grow at least as $`e^{m\min_K\chi/2}`$ while $`\|M_m^{-1}\|\le r^{-1/2}`$. If $`d(M_m v,y)<r`$, a unit representative of $`y`$ is within $`2r`$ of the normalized vector $`M_m\hat v`$. Applying the inverse contradicts these bounds. Average the starting line with its stationary law. In particular the negative logarithmic distance to any fixed line has uniformly bounded integral.
2. Uniformly on $`K`$, $`\mathbb E\log\|M_n\|=n\chi+O(1)`$. Indeed averaging log vector length at the stationary starting line gives $`n\chi`$ by the stationary formula. Its deficit from log norm is bounded by the negative log distance to the contracting right singular line, integrable by part 1. The same bounded remainder holds for a fixed starting line by DD, Proposition 3.8. Alternatively we can and will average the starting line once with smooth uniform area, for which the same singular-line estimate is immediate.

For the **right** product $`g_1\cdots g_n`$ the point $`M_n v`$ converges almost surely for a uniform independent starting line, with limiting distribution $`\nu_\lambda`$. One direct proof is that $`(M_n)_*\nu_\lambda`$ is a measure-valued martingale by stationarity. The norm grows exponentially almost surely by (1). Outside a shrinking neighborhood of the contracting right singular line the images therefore concentrate at the expanding left singular line, and the neighborhood has vanishing stationary mass by part 1. Thus the martingale limit is a point mass. A uniform independent initial line misses those neighborhoods eventually by summability, taking for example radius $`e^{-n\chi/2}`$. The limit point does not depend on the initial line outside this null set. These assertions are needed at one fixed base parameter and almost everywhere for a fixed parameter probability. Fubini suffices throughout.

## 2. Jensen equality transfers to every group element

Let $`o`$ be interior to $`K`$ and $`m`$ a probability on $`K`$ satisfying

```math
u(o)\le\int u\,dm
```

for every $`u`$ continuous on $`K`$ and psh inside. Write $`J u=\int u\,dm-u(o)`$. Assume $`J\chi=0`$. We prove

```math
J\ell(g)=0\qquad(g\in G).
\tag{2}
```


### 2.1. Heights on rays

For a one-sided ray $`r=(g_1,g_2,\ldots)`$ of independent letters let $`p_\lambda(r)`$ denote the boundary line just constructed. It is defined simultaneously at $`o`$ and $`m`$-almost everywhere, for almost every ray. For each law use a fixed initial line $`v`$ chosen as follows. At every $`n`$,

```math
H_n(r)=J\big(\lambda\mapsto \log\|M_n(\lambda)\hat v\|\big)\ge0
```

by plurisubharmonicity. The expectation over rays and a uniform independent initial line is bounded independently of $`n`$, by Section 1 and $`J\chi=0`$. By Fatou and Fubini we can fix $`v`$ with the above boundary convergence and with

```math
H(r)=\liminf_n H_n(r)
```

nonnegative and integrable over rays. This uses the simultaneous construction at $`o`$ and for $`m`$, without any assumption of convergence on an open parameter neighborhood.

For any letter $`a`$ of positive probability, prepending it preserves null sets in the sense that the prefixed law is absolutely continuous. The cocycle identity and dominated convergence for the single-letter increment give

```math
p_\lambda(ar)=\rho_\lambda(a)p_\lambda(r),\qquad
H(ar)-H(r)=J\big(\sigma_\lambda(a,p_\lambda(r))\big).
\tag{3}
```

Indeed the bounded added term in $`H_{n+1}(ar)-H_n(r)`$ converges, so passing to the liminf gives equality. Iterate for every finite allowed prefix. The countably many identities can all be imposed on full-measure sets. Denote the resulting future data by $`p,H^+`$ for $`\mu`$ and the inverse-law data by $`q,H^-`$ for $`\check\mu`$.

### 2.2. A two-sided identity

Use independent letters indexed by the integers. At the cut after zero, the future ray is $`r=(g_1,g_2,\ldots)`$ and the inverse past is $`b=(g_0^{-1},g_{-1}^{-1},\ldots)`$. Consider

```math
Z=H^+(r)+H^-(b)+J\log d(p_\lambda(r),q_\lambda(b)).
```

This is finite almost surely, by independence of the two lines at each fixed parameter, Section 1 and Fubini. Move the cut one step to the left. The future gains $`g_0`$, the inverse past loses $`g_0^{-1}`$, so both lines are acted on by $`\rho_\lambda(g_0)`$. Both heights change by the respective forward cocycles in (3), using the inverse identity for the past. Their changes cancel the log distance change because

```math
\log d(Ax,Ay)-\log d(x,y)=-\log\|A\hat x\|-\log\|A\hat y\|
```

for determinant one. Therefore $`Z`$ is invariant under the two-sided shift and constant almost surely by ergodicity.

Insert at the front of $`r`$ a finite word in the step support for any prescribed $`g`$. This is possible by semigroup generation. The joint law with $`b`$ is absolutely continuous with respect to the original one, so the constant is unchanged. Subtract the original equality and apply (3). Suppressing the ray arguments, we obtain

```math
J\log|\det(\rho_\lambda(g)\hat p_\lambda,\hat q_\lambda)|
=J\log d(p_\lambda,q_\lambda).
\tag{4}
```

In particular the right side is independent of $`g`$. The logarithms here need only be measurable, since $`J`$ is being used as a difference of integrals. All integrals exist by the log-distance bounds and the norm bounds for a fixed word.

At each fixed parameter, the expectation of the log determinant on the left is $`\log\|\rho_\lambda(g)\|+O(1)`$, uniformly in $`g,\lambda`$. First average the log distance of the image from the independent past line. Then compare the vector log norm to the operator log norm by the contracting singular line, as in Section 1. Apply (4) to $`g^j`$, average, divide by $`j`$, and let $`j`$ tend to infinity. The spectral radius formula and the uniform bound by $`\sup_K\log\|\rho_\lambda(g)\|`$ give (2).

### 2.3. Irrational elliptic constraints

If $`\operatorname{tr}^2\rho_o(g)`$ belongs to $`(0,4)`$, its log spectral radius is zero. By (2) and nonnegativity, $`\ell_\lambda(g)=0`$ on the support of $`m`$, so $`u(\lambda)=\operatorname{tr}^2\rho_\lambda(g)`$ is real in $`[0,4]`$ there. The Jensen identity is equality on real parts of holomorphic functions, by using both signs. Apply it to $`(u-u(o))^2`$. Its real part is nonnegative on the support and zero at $`o`$. Consequently

```math
\operatorname{supp}m\subset\{u=u(o)\}.
\tag{5}
```


## 3. Full-rank sets of elliptic conditions

We give the parameter argument to ensure that (5) suffices. Every open set $`U`$ meeting the bifurcation locus contains a point $`o`$ with $`q`$ words whose squared traces have independent complex differentials there, all taking values of infinite-order elliptics.

For the first word use DD, Corollary 2.7: a nonconstant squared trace hits an assigned level in $`(0,4)`$ in every such open set. One can also use their Theorems 3.9 and 4.7 with a level avoiding the countably many constant traces. In a small coordinate ball a nonconstant holomorphic trace attaining a real interior level attains an interval of these levels at regular points. Indeed restrict to a complex line through the point on which the function is nonconstant and use the one-variable open mapping theorem, avoiding the isolated critical points' values. Take $`4\cos^2\theta`$ with $`\theta/\pi`$ irrational. Take a small connected smooth level patch inside $`U`$.

On a positive-dimensional patch take the quotient of the original group by the common kernel on that patch. It is finitely generated. Each of the countably many remaining nonidentity elements vanishes as a group relation on at most a proper analytic subset. By Baire some representation is faithful on the quotient. Non-elementarity persists and the characters are still pairwise nonconjugate. The pushed step law generates as a semigroup and still has the exponential moment since generator lengths can only decrease for the quotient generating system. The first imposed word is an infinite-order elliptic everywhere on the patch. Thus every image is nondiscrete, and the bifurcation locus for this new family is the entire patch.

Apply the same one-trace assertion in the patch and lift the new word to the original group. A regular level in the patch adds an independent differential. Keep the new patch small and repeat until the dimension is zero. This use of a quotient at each stage avoids making a generic faithfulness assumption on a special level of the original family.

## 4. Excluding maximality

Suppose $`T^q`$ vanishes on some open set $`U`$ meeting $`\mathrm{Bif}`$. Choose $`o`$ as above and a small closed ball $`K`$ about it inside $`U`$ on which the combined trace map is injective, by the holomorphic inverse function theorem. The Bedford–Taylor maximality criterion makes $`\chi`$ maximal there. In particular any continuous psh competitor bounded above on the boundary by $`\chi`$ is bounded above inside by $`\chi`$. This is the homogeneous Monge–Ampère comparison principle, see [Levenberg, Section 8](https://www.math.stonybrook.edu/~ebedford/PapersForM543/LevenbergNotes.pdf).

For clarity the required equality measure follows by elementary duality. For continuous real boundary data $`b`$ put

```math
P(b)=\sup\{u(o): u\in C(K),\ u\ \text{psh inside},\ u|_{\partial K}\le b\}.
```

This finite superlinear functional preserves constants, is monotone and is Lipschitz for the supremum norm. Maximality gives $`P(\chi|_{\partial K})=\chi(o)`$. Hahn–Banach applied to the negative functional gives a real linear majorant of $`P`$ touching there. This is positive by monotonicity and takes one to one by testing constants of both signs. It is integration against a probability $`m`$ on $`\partial K`$. Testing the boundary restriction of each competitor shows precisely the Jensen inequalities of Section 2 and $`J\chi=0`$.

Now (5) for all $`q`$ words puts the support of $`m`$ in their common fiber, which in $`K`$ consists only of the interior point $`o`$. This contradicts boundary support. We have proved $`\mathrm{Bif}\subset\operatorname{supp}T^q`$. The supports of powers are nested by the local definition $`T^{k+1}=dd^c(\chi T^k)`$, and $`\operatorname{supp}T=\mathrm{Bif}`$ by DD. This proves the theorem.

## Relation to earlier results

[Deroin and Dujardin, Theorem D for complex projective structures](https://arxiv.org/abs/1308.0541) addresses the Bers boundary in a specific family. Here the one-current stability and trace results are used on successive character families. The transfer of Jensen equality from the random exponent to **every** marked spectral radius is the step giving full top power support for the general family in the question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
