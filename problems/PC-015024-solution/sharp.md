# Sharp cost of disturbing a four-level spectator

Let $`A`$ be the two-mass path register and $`R`$ an equal-dimensional logical reference. Write $`d=4`$. As in the [main argument](proof.md), remove known free reference motion and use the full trace norm without dividing by two.

**Operational assumptions.** First suppose every joint state is admissible. Preparation consistency and physical output probabilities give a positive trace-preserving linear rule $`G`$ on the joint system. No complete positivity assumption on $`G`$ is made. Calibrate the map of interest with a maximally mixed reference,

```math
\Phi(a)=\operatorname{Tr}_R G(a\otimes I/d).
```

Measure one number, the mean probability of failing to recover the initial pure reference state, with the path input *maximally mixed*:

```math
e=1-\mathbb E_P\operatorname{Tr}\big[(I\otimes P)G(I/d\otimes P)\big].
```

Use uniform pure $`P`$, or just the **20 equally likely projectors** specified below. This quantity includes ordinary errors of the spectator apparatus. A reference which does not read out the branch can still contribute to $`e`$.

## Result

In diamond norm, let $`\Delta(\Phi)=\min_{\Lambda\ {\rm CPTP}}\|\Phi-\Lambda\|_\diamond`$. Then

```math
\boxed{\quad \Delta(\Phi)\le\min\{(d+1)e,d-1\}=\min\{5e,3\}.\quad} \tag{1}
```

**At every value** $`0\le e\le1`$ this is attained in the stated class of positive joint rules. In particular arbitrarily small errors cannot certify exact CP. If $`e=0`$ then the actual joint rule itself equals $`\Phi\otimes{\rm id}_R`$. If the calibrated map differs from the intended map by at most $`\eta_\diamond`$ in diamond norm, add $`\eta_\diamond`$ to the bound by the triangle inequality.

These are different inputs to the inference from those in Section 2 of the [main argument](proof.md). There only one entangled input is required. Here the information about the reference is much less demanding, while the positivity assumption is stronger. Section 6 below also gives a finite-domain variant.

## 1. Tools and finite averages

For a Hermiticity-preserving trace-preserving map,

```math
\Delta(\Phi)=\|\Phi\|_\diamond-1,\qquad
 \|\Phi\|_\diamond=\max_{\chi}\|(\Phi\otimes{\rm id})(\chi)\|_1, \tag{2}
```

where $`\chi`$ ranges over pure states on $`A\otimes R`$. I use the diamond norm formula and decomposition theorem of [Regula, Takagi and Gu, Eqs. (14)–(15) and Theorem 3](https://arxiv.org/pdf/2102.07773). Specifically $`\Phi=(1+s)\Lambda_+-s\Lambda_-`$ for channels with $`1+2s=\|\Phi\|_\diamond`$. Thus the distance to $`\Lambda_+`$ is at most $`2s`$. The triangle inequality with any channel gives the reverse bound. The cited paper uses an unnormalized Choi vector. Here $`|\Omega\rangle=\sum_i|ii\rangle/\sqrt d`$ is normalized and $`\Omega`$ denotes its projector.

For any positive map $`B`$ put $`h(u)=\operatorname{Tr} B(uu^\dagger)`$. Then

```math
\|B(uv^\dagger)\|_1\le\sqrt{h(u)h(v)}. \tag{3}
```

Indeed, in an eigenbasis of a unitary attaining trace-norm duality, the diagonal entries after applying $`B`$ are positive linear functionals on the input. Apply Cauchy–Schwarz to each functional and once more to their sum. In particular $`\|\Phi\|_\diamond\le d`$ by expanding a pure input in Schmidt form and bounding the square of the sum of Schmidt coefficients by $`d`$. This proves the second cap.

Take five bases, the simultaneous eigenbases of these commuting Pauli triples. Juxtaposition denotes tensor product.

```math
(XI,IX,XX),\quad(YI,IY,YY),\quad(ZI,IZ,ZZ),\quad
 (XY,YZ,ZX),\quad(YX,ZY,XZ).
```

Their 20 projectors have the Haar second moment

```math
\mathbb E P\otimes P=(I+S)/[d(d+1)], \tag{4}
```

where $`S`$ swaps two registers. Indeed expand the four eigenprojectors in each basis in the identity and the three Paulis divided by four. All cross terms average to zero and each nonidentity Pauli occurs in one basis. Use $`\sum_Q Q\otimes Q=dS`$ over all 16 Hermitian Paulis. This also proves that they span. The uniform pure-state average gives the same identity by unitary invariance on the symmetric subspace and trace one. The integrand defining $`e`$ is quadratic in $`P`$, so (4) suffices. See also [Klappenecker and Rötteler](https://arxiv.org/abs/quant-ph/0502031).

For later use choose one basis uniformly, then an ordered pair $`u,v`$ of **distinct** vectors in it uniformly. Each vector separately is uniform over the 20. If $`C=uv^\dagger`$, then

```math
d\Omega-I\otimes I/d=(d^2-1)\mathbb E(C\otimes\overline C). \tag{5}
```

In one basis the sum over all ordered pairs including the diagonal is $`d\Omega`$. Subtract the diagonal terms using (4) transposed in the second factor and divide by $`d(d-1)`$.

## 2. What reference averaging preserves

Average $`G`$ over conjugations by $`I\otimes U`$ on input with the inverse on output. Use the uniform two-qubit Clifford group modulo phases, generated here by single-qubit Hadamard and phase gates and controlled NOT. Call the averaged rule $`G_0`$. It remains positive and trace preserving, and leaves $`\Phi`$ and $`e`$ unchanged. For $`e`$ use the uniform pure-state representation.

For clarity, each Clifford conjugation is a signed permutation of the Hermitian Paulis. The kernel of this action is scalar, so the projective group is finite. Averaging over its Pauli subgroup removes all off-diagonal Pauli blocks of the superoperator on $`R`$ because the conjugation sign characters are distinct. The remaining 15 nonidentity diagonal blocks become equal: local gates permute the three axes, and controlled NOT and swaps link one-site with two-site support. Thus on product matrices, with a linear map $`B`$,

```math
G_0(a\otimes b)=\Phi(a)\otimes b-
 B(a)\otimes(d b-\operatorname{Tr}(b)I). \tag{6}
```

The identity block follows from calibration. This elementary twirl is consistent with the unitary-design construction of [Dankert et al.](https://arxiv.org/abs/quant-ph/0606161).

When $`b`$ is a pure projector, the compression to any unit vector perpendicular to it gives $`B(a)`$. Hence $`B`$ is positive. Write

```math
H=B^*(I),\quad \alpha=\operatorname{Tr}H/d,\quad
 h(u)=u^\dagger H u,\quad e=(d-1)\alpha.
```

The last equality follows by summing the perpendicular outcomes in (6). At this point $`h`$ can be highly anisotropic. Replacing it by its largest value would lose the sharp constant for the measured average.

## 3. Filtering on opposite sides

For a pure input write the same normalized ket in two ways,

```math
|\chi\rangle=(X\otimes I)|\Omega\rangle=(I\otimes F)|\Omega\rangle,\qquad
 F=X^T,\quad \operatorname{Tr}XX^\dagger=d.
```

Let $`\chi`$ denote its projector, $`b=\operatorname{Tr}(H XX^\dagger)/d`$ and $`Y=(\Phi\otimes{\rm id})(\chi)`$. We need two upper bounds on $`\|Y\|_1`$, one increasing with $`b`$ and the other decreasing.

**Filter on the path side before applying the rule.** By (5)–(6),

```math
Y-G_0(\chi)=(d^2-1)\mathbb E[B(X C X^\dagger)\otimes\overline C].
```

Here $`\|\overline C\|_1=1`$. The norm of the other factor is at most $`\sqrt{h(Xu)h(Xv)}`$ by (3), with average at most $`b`$ by arithmetic-geometric means and $`\mathbb E P=I/d`$. Positivity and unit trace of $`G_0(\chi)`$ give

```math
\|Y\|_1\le 1+(d^2-1)b. \tag{7}
```


**Filter on the reference side after applying the rule.** Use $`Z=(I\otimes F)G_0(\Omega)(I\otimes F^\dagger)\ge0`$. Now

```math
Y-Z=(d^2-1)\mathbb E[B(C)\otimes F\overline C F^\dagger].
```

Writing $`f(u)=\|F\bar u\|^2=u^\dagger XX^\dagger u`$, the norm of a term inside this expectation is at most $`\sqrt{h(u)f(u)h(v)f(v)}`$. Its expectation is therefore bounded by

```math
\mathbb E h(u)f(u)=\frac{d\alpha+b}{d+1}
```

by the second moment (4). It is important to keep the trace change in this second filtering. Indeed (6) gives

```math
Y-Z=d(B\otimes{\rm id})(\chi)-B(I/d)\otimes FF^\dagger,
 \qquad
 \operatorname{Tr}Z=1-db+d\alpha .
```

Thus the second bound is

```math
\|Y\|_1\le 1-db+d\alpha+(d-1)(d\alpha+b)=1+d^2\alpha-b. \tag{8}
```

For $`b\le\alpha`$ take (7), for $`b\ge\alpha`$ take (8). In either case the bound is $`1+(d^2-1)\alpha=1+(d+1)e`$. Maximizing and using (2) proves (1).

**Exact endpoint.** For $`e=0`$ the *unaveraged* failure probability at every pure reference and $`I/d`$ on the paths is zero by nonnegativity and continuity. Each path input $`a`$ satisfies $`0\le a\le I`$, so its failure probability for that reference is zero too. Pure marginals then force products. Comparing the two ensembles of every two-dimensional maximally mixed state as in Section 1 of [the main argument](proof.md) gives $`G=\Phi\otimes{\rm id}_R`$ itself.

## 4. Sharpness for every failure probability

Let $`T`$ be basis transposition and $`D_q(b)=qb+(1-q)\operatorname{Tr}(b)I/d`$. For

```math
-1/(d-1)\le q\le 1/(d+1)
```

the joint map $`T\otimes D_q`$ is positive and trace preserving. It is global transposition followed by $`\mathrm{id}\otimes(D_q T)`$, where $`D_q T`$ is a channel since its unnormalized Choi matrix $`qS+(1-q)I/d`$ is positive. Its calibrated path rule is $`T`$ and its mean reference failure is $`(d-1)(1-q)/d`$. This realizes all $`e`$ from $`(d-1)/(d+1)`$ through 1. On $`\Omega`$ the formal identity extension of $`T`$ gives $`S/d`$ of norm $`d`$, so the cap $`d-1`$ is reached.

For smaller $`e`$ mix $`T\otimes D_{1/(d+1)}`$ with the joint identity, with weight $`p=(d+1)e/(d-1)`$ on the former. On $`\Omega`$ the formal identity extension of the calibrated path rule gives

```math
(1-p)\Omega+pS/d .
```

The two summands have aligned signs since $`S`$ acts as the identity on the symmetric subspace containing $`|\Omega\rangle`$. The norm is $`1-p+pd=1+(d+1)e`$. Equations (1)–(2) give equality. These extremizers are logical countermodels under positivity. No transposition dynamics of a gravitational field is being proposed.

## 5. A usable finite-precision statement

For the four-path problem with all joint inputs admissible, each trial may prepare the maximally mixed path state by classical path randomization, choose one of the 20 code states uniformly, and test its return at readout. Under independent trials of the same rule, the number of failures is binomial. For example, after $`N`$ trials fixed in advance with zero failures a one-sided upper confidence limit for $`e`$ at confidence $`1-\gamma`$ is $`1-\gamma^{1/N}`$, by inverting $`(1-e)^N`$. More generally for $`k<N`$ failures take the unique upper limit $`e_U`$ for which

```math
\sum_{j=0}^k \binom Nj e_U^j(1-e_U)^{N-j}=\gamma .
```

Take $`e_U=1`$ when $`k=N`$. The event of undercoverage is a lower binomial tail of probability at most $`\gamma`$, by monotonicity. Hence the corresponding limit on the channel distance is $`\min(5e_U,3)`$. An independently bounded systematic undercount in failure probability must be added to $`e_U`$ before using the bound. Entangled-input admissibility, preparation consistency, calibration and the logical subsystem interpretation remain hypotheses. Return frequencies alone do not test all of them.

## 6. How much joint positivity does the bound use?

For a fixed calibrated positive trace-preserving $`\Phi`$ take one maximizing $`\chi`$ in (2), which exists by compactness. With product inputs admissible, it is enough to assume positivity of the joint outputs on the two finite orbits of $`\Omega`$ and $`\chi`$ under Clifford rotations on $`R`$. The operational domain can be just the convex hull of the products and those orbits. Indeed product projectors affinely span the trace-one space, so preparation consistency fixes a common linear extension. Its average $`G_0`$ still has (6), $`B`$ is positive by the products, and only $`G_0(\Omega)`$ and $`G_0(\chi)`$ needed to be positive in (7)–(8). If the chosen $`\chi`$ comes with a certified upper gap $`\xi`$ in the maximization, add $`\xi`$ to the linear bound.

Even the use of products can be made finite if one includes some explicit data checks. Include a spanning set of product projectors, the calibration and survival settings, and the two entangled orbits. Use the linear extension from the spanning set, checking consistency with all other preparations by normalized mixture equalities as in the main proof. Compute $`B`$ by (6). For the 60 ordered pairs in (5) require $`h\ge0`$ on $`u,v,Xu,Xv`$ and check (3) on the pairs $`(u,v)`$ and $`(Xu,Xv)`$. These finite inequalities suffice in place of the positivity of $`B`$ in Section 3. They are automatic on the full product domain. If they fail for a restricted preparation set, this finite version of the certificate does not apply.

[sharp.py](sharp.py) checks the Pauli bases, all 60 terms, the signed-permutation average, both filters on examples with nonconstant $`h`$, and the sharpness family. See the [transcript](sharp.txt).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
