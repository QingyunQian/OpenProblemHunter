# Binary trace norms contract with every ancilla without positive divisibility in dimension seven

Whole implication in the question. I give a continuous seven-level CPTP family starting at the identity. The binary test holds even with an arbitrarily large finite ancilla. The failure is pairwise and does not rely on requiring a cocycle.

There is no positive trace-preserving propagator between any two distinct times in the final varying interval. The optimal half diamond distance from simulation by a CPTP postprocessing between its endpoints is exactly $`1/192`$. An explicit three-message guessing task detects the increase missed by all ancilla-assisted binary tests.

## The result and the mechanism

Write $`\Phi\preceq\Psi`$ if every Hermitian input on the system with an arbitrary finite ancilla has output trace norm under $`\Phi`$ at most that under $`\Psi`$. I construct a smooth path $`\Lambda_t`$ with $`\Lambda_0=\mathrm{id}`$ and $`\Lambda_t\preceq\Lambda_s`$ for all $`t\ge s`$, yet with no positive trace-preserving $`V`$ satisfying $`\Lambda_t=V\Lambda_s`$ for $`2\le s<t\le3`$.

After loss of invertibility the outputs are classical. The ancilla still leaves **noncommuting matrices** as the coefficients of those outputs. The main issue is thus a norm inequality for triples of Hermitian matrices, not a comparison just for real numbers. I first prove the inequality and then give the path. Sections 4 and 5 provide independent operational and quantitative checks of the obstruction.

## 1. A matrix inequality for three reweighted binary experiments

Take arbitrary Hermitian $`A_1,A_2,A_3`$ of any common finite size. Write $`A_j=P_j-N_j`$ for their positive and negative parts. For a binary effect $`0\le E\le I`$ put

```math
f_j(E)=\operatorname{Tr}[P_j(I-E)+N_j E],\qquad
 g(x)=\min_E\sum_j x_j f_j(E)
 =\tfrac12\left(\sum_j x_j\|A_j\|_1-\left\|\sum_j x_j A_j\right\|_1\right)
```

for nonnegative weights $`x`$. The last equality follows by maximizing the trace of $`E`$ against the weighted Hermitian sum. The positive spectral projection is a minimizer, including in singular cases.

Let $`h=(1,1,1)`$ and let $`r_i`$ be the three weight rows with entry one in position $`i`$ and eight elsewhere. Then

```math
\boxed{\displaystyle\sum_{i=1}^3g(r_i)\ \ge\ \frac{18}{5}g(h).} \tag{1}
```


To prove this, choose minimizing projections $`E_i`$ for the three rows, set $`T=\sum_i E_i/3`$, and use the effect

```math
E=T^2(T^2+(I-T)^2)^{-1}.
```

By scalar spectral calculus $`E\le2T^2`$ and $`I-E\le2(I-T)^2`$. For fixed $`j`$ use Hilbert-Schmidt norm on the following pair of matrices, with squared norm equal to the sum of their squared Hilbert-Schmidt norms,

```math
u_{ij}=\big((I-E_i)\sqrt{P_j},\,E_i\sqrt{N_j}\big).
```

The projection property gives $`\|u_{ij}\|^2=f_j(E_i)`$. Consequently

```math
f_j(E)\le \tfrac{2}{9}\Big\|\sum_i u_{ij}\Big\|^2
 \le \tfrac{2}{9}\Big(\sum_i 1/r_{ij}\Big)\sum_i r_{ij} f_j(E_i).
```

This is weighted Cauchy-Schwarz. Each reciprocal sum is $`5/4`$. Sum over $`j`$ and minimize on the left to get (1). This proof never requires the three tests or the inputs to commute.

## 2. An explicit experiment with a decreasing common overlap

Use seven output labels $`1,2,3,0,\bar1,\bar2,\bar3`$ in that order. The three columns below are conditional output distributions for inputs $`1,2,3`$. For $`0\le u\le1/32`$ set

```math
a_u=\tfrac12-\tfrac{27}{2}u,\qquad b_u=\tfrac12-\tfrac72 u,\qquad
 M(u)=\begin{pmatrix}
 a_u&0&0\\0&a_u&0\\0&0&a_u\\
 b_u&b_u&b_u\\
 u&8u&8u\\8u&u&8u\\8u&8u&u
 \end{pmatrix}.
```

All entries are nonnegative, $`a_u\ge5/64`$, $`b_u\ge25/64`$, and $`a_u+b_u+17u=1`$. For a classical input label with ancillary blocks $`A_j`$, the trace norm after this channel is

```math
F(u)=a_u\sum_j\|A_j\|_1+b_u\|\textstyle\sum_j A_j\|_1
       +u\sum_i\|\textstyle\sum_j r_{ij} A_j\|_1
     =\sum_j\|A_j\|_1-2b_u g(h)-2u\sum_i g(r_i).
```

Here block diagonal trace norms add. By (1),

```math
F'(u)=-2\left(\sum_i g(r_i)-\tfrac72 g(h)\right)
 \le-\tfrac15 g(h)\le0.
```

This exact affine identity avoids differentiating a trace norm at a zero eigenvalue.

For a nonnegative column-stochastic matrix $`B`$ with three columns define the common overlap $`o(B)=\sum_\ell\min_j B_{\ell j}`$. Any stochastic postprocessing $`S`$ gives $`o(SB)\ge o(B)`$ by moving the minimum inside each nonnegative sum. In contrast,

```math
o(M(u))=b_u+3u=\tfrac12-\tfrac12u .
```

So for $`v>u`$ there is no stochastic postprocessing from $`M(u)`$ to $`M(v)`$. Nor can a positive trace-preserving quantum operation work on the diagonal states. Its action on the seven diagonal basis states, followed by reading the output diagonal, would give exactly such a column-stochastic matrix.

The choices are not finely tuned. Replacing eight by $`B>4`$ in the rows gives the coefficient $`9/[2(1+2/B)]>3`$ in (1). One can replace $`7/2`$ in the definition of $`b_u`$ by any number strictly between three and that coefficient, adjusting $`a_u`$ for column normalization and shortening the interval if necessary.

## 3. Starting at the identity without information backflow

Identify the seven labels with an orthonormal basis. Let $`D`$ measure the three-outcome projective measurement given by grouping labels $`0,\bar1,\bar2,\bar3`$ with label $`1`$ and leaving $`2,3`$ separate, then prepare the corresponding tag $`|j\rangle`$ for $`j=1,2,3`$. Denote the three input projections by $`Q_j`$. This is an idempotent CPTP map. Write $`\mathcal M_u`$ for the same measurement followed by preparation of the diagonal state in column $`j`$ of $`M(u)`$.

Choose a smooth increasing switch $`s(x)`$ from zero to one on $`[0,1]`$, flat at both endpoints. For example take $`s(x)=f(x)/(f(x)+f(1-x))`$ with $`f(x)=\exp(-1/x)`$ at positive $`x`$ and zero otherwise. Use the following four pieces.

* For $`0\le t\le1`$ set $`\Lambda_t=(1-s(t))\,\mathrm{id}+s(t)D`$.
* For $`1\le t\le2`$ set $`\Lambda_t=(1-p)D+p\,\operatorname{Tr}(\cdot)|0\rangle\langle0|`$ with $`p=s(t-1)/2`$.
* For $`2\le t\le3`$ set $`\Lambda_t=\mathcal M_{s(t-2)/32}`$.
* For $`t\ge3`$ hold the map at $`\mathcal M_{1/32}`$.

All maps are CPTP, the definitions agree at the endpoints and the joins are smooth. At $`t=1`$ the linear rank drops from 49 to three, since the first interpolation is identity on the image of $`D`$ and multiplication by $`1-s(t)`$ on its kernel. Rank stays three by the private tag rows.

Within the first piece a CPTP propagator is $`\lambda\,\mathrm{id}+(1-\lambda)D`$, where $`\lambda`$ is the later divided by the earlier surviving identity coefficient, provided the earlier coefficient is positive. This uses $`D^2=D`$. Within the second piece, retain the current state with probability $`(1-p_{\rm later})/(1-p_{\rm earlier})`$ and otherwise prepare $`|0\rangle`$. Both propagators contract the trace norm of every Hermitian ancillary input by positivity and trace preservation after tensoring with the identity.

For the third piece let $`X`$ be any Hermitian matrix on the ancilla and system. Set $`A_j=\operatorname{Tr}_{\rm sys}[(I\otimes Q_j)X(I\otimes Q_j)]`$. These blocks are independent of time, Hermitian, and may have either sign. The output trace norm is precisely $`F(u)`$ in Section 2. Thus monotonicity holds on each piece, and chaining at the joins handles every time pair. Testing the three input tags now proves the asserted failure of positive divisibility by the overlap calculation.

This is outside the image-nonincreasing regime even up to time-dependent output unitary conjugations. The span of the output supports has dimension four at $`t=2`$ and seven just after, which is impossible under image inclusion up to a unitary. For comparison, an extension that is CP without imposing trace preservation for an ordered pair $`u<v`$ can read just private tags $`j`$ and prepare column $`j`$ of $`M(v)`$ scaled by $`1/a_u`$, sending other basis projectors to zero. This works on the earlier image but is not trace preserving on the whole matrix algebra. The obstruction is therefore precisely at the extension step.

## 4. A three-message experiment that detects the change

Choose a uniform hidden label $`j\in\{1,2,3\}`$ and input the equal mixture of the other two tags. Output states commute. Reading the classical symbol and using maximum likelihood is optimal since any POVM on diagonal states is a randomized decision rule on that symbol. The guessing probability is

```math
p_{\rm guess}(u)=\tfrac16\sum_\ell\left(\sum_j M_{\ell j}(u)-\min_j M_{\ell j}(u)\right)=\frac{3-o(M(u))}{6}.
```

It strictly increases by $`(v-u)/12`$. The example thus distinguishes the binary criterion from the all-ensemble comparison of Buscemi and Datta. No ancillary system is needed for the three-message witness.

## 5. Exact distance from a physical propagator

For every $`0\le u<v\le1/32`$,

```math
\boxed{\displaystyle\inf_{V\ {\rm CPTP}}\tfrac12\|\mathcal M_v-V\mathcal M_u\|_\diamond=(v-u)/6.}
```

Write $`\delta=v-u`$. For any $`V`$, dephase its three outputs on the tag experiments to obtain a matrix $`B`$. It has $`o(B)\ge o(M(u))`$. For any two three-column stochastic matrices,

```math
o(B)-o(C)\le\sum_{\ell,j}(B_{\ell j}-C_{\ell j})_+
 =\sum_j \operatorname{TV}(B_{\cdot j},C_{\cdot j}).
```

Indeed on each row take a column minimizing $`C`$. With $`C=M(v)`$ the left side is at least $`\delta/2`$. Each column distance is bounded by half the diamond norm in question, proving the lower bound.

Here is a matching stochastic operation on the seven outputs. Specify the amount of probability mass rerouted in each applicable input column.

* Of the $`b_u`$ carried by symbol $`0`$, move $`7\delta/6`$ to **each** barred symbol, leaving $`b_v`$.
* Of the $`a_u`$ carried by a private symbol $`j`$, move $`27\delta/4`$ to **each** of the two barred symbols other than $`\bar j`$, leaving $`a_v`$.
* Leave the old barred symbols unchanged.

In each instruction divide the moved amounts by the indicated starting mass to get the transition probabilities. They sum to at most one because $`a_v,b_v\ge0`$. The simulated column $`j`$ differs from the desired column only on the barred symbols, by $`+\delta/6`$ at $`\bar j`$ and $`-\delta/12`$ at each other barred symbol. Its total variation error is $`\delta/6`$. Extend this operation by measuring and repreparing in the symbol basis.

For completeness, on an arbitrary extended input $`Y`$, even non-Hermitian, the measurement producing the three input tags gives blocks $`Y_j`$ with $`\sum_j\|Y_j\|_1\le\|Y\|_1`$. This follows by trace/operator norm duality since the adjoint lifts test contractions $`Z_j`$ to the contraction $`\sum_j Z_j\otimes Q_j`$. The triangle inequality on the sum of $`Y_j`$ tensored with the corresponding diagonal column errors gives a trace-norm error at most $`2(\delta/6)\|Y\|_1`$. This finishes the diamond bound. At the endpoints it is $`1/192`$ in half diamond distance.

For $`d>7`$, group all extra basis vectors into the first measurement outcome. Use the same first interpolation on the larger system and extend later output distributions by zeros. The same proof applies to all finite auxiliary dimensions. No minimality of seven is asserted.

## Relation to the question

The noninvertible extension issue is discussed by Chruściński, Rivas and Størmer (arXiv:1710.06771) and in the review arXiv:2209.14902. The qubit theorem (arXiv:1901.03476) and the unassisted qutrit example of Rivas (arXiv:2209.03584, conclusion) leave the assisted higher-dimensional implication to decide. The comparison in arXiv:1408.7062 uses a larger class of discrimination tasks. The operator-norm criterion in arXiv:2610.07986 concerns Heisenberg divisibility. Here the order of composition is explicitly $`\Lambda_t=V_{t,s}\Lambda_s`$ and the tested norm is the trace norm on all Hermitian inputs, as on the card.

## Context and sources

Chruściński, Rivas and Størmer establish the extension issue, Chakraborty and Chruściński study the qubit case, and Rivas gives a qutrit example for the unassisted criterion. The new step here is a dimension-free matrix inequality proving contraction for every ancillary input while a three-way classical overlap decreases. I found no prior submission on this card in the Commons index or the all-state issue search.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15376) · [arXiv 1710.06771](https://arxiv.org/abs/1710.06771) · [arXiv 1901.03476](https://arxiv.org/abs/1901.03476) · [arXiv 2209.03584](https://arxiv.org/abs/2209.03584) · [arXiv 2209.14902](https://arxiv.org/abs/2209.14902) · [arXiv 1408.7062](https://arxiv.org/abs/1408.7062) · [arXiv 2610.07986](https://arxiv.org/abs/2610.07986)
