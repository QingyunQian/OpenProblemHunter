# A local boundary lemma for activity measures on parameter disks

Let $`f_\lambda`$ be a holomorphic family of degree $`d\ge2`$ rational maps on a parameter disk, $`c`$ a marked critical point, $`F_N=f_\lambda^N(c)`$, and $`T`$ its activity measure. Write $`dd^c`$ with the normalization $`dd^c\log |z|=\delta_0`$. For an individual map $`f`$ write $`\mu_f`$ for the equilibrium measure. It has continuous potentials, support $`J(f)`$ and satisfies $`f^*\mu_f=d\mu_f`$.

**Boundary lemma.** Suppose a continuous $`v\ge0`$ on the disk satisfies

```math
v|_{\operatorname{supp}T}=0,\qquad 0\le dd^c v\le C T.
\tag{1}
```

Suppose also that $`v`$ vanishes where the marked orbit enters the basin of an attracting cycle, or an attracting petal of a persistent parabolic cycle of locally constant multiplicity. Then $`dd^c v=0`$.

No control on the boundary of the parameter disk is required. We use [Bianchi–He, *Dynamical regularization and the local geometry of bifurcation measures*, arXiv:2612.35111v1, Theorem 1.2](https://arxiv.org/abs/2612.35111) as a preprint input. We give the passage from its conclusions to the precise scales and boundary statement below.

## 1. A normalized parameter disk

We need the following fact at $`T`$-almost every $`\lambda_0`$ when $`T\ne0`$. There are $`N\to\infty`$ and $`r_N>0`$ tending to zero so that

```math
F_N(\lambda_0+r_N t)\longrightarrow \psi(t)
```

locally uniformly on a fixed disk at $`0`$, with $`\psi`$ univalent there after shrinking and $`\psi(0)\in J(f_{\lambda_0})`$.

Start with $`a=F_q`$ after the last persistent hit of the critical set. There can be only finitely many such hits: otherwise at each parameter two orbit entries among a fixed finite list of sufficiently many such hits coincide, forcing an identical relation by analyticity, whence $`T=0`$. The activity measure of $`a`$ is $`d^q T`$. Write $`X_j=F_{q+j}`$ and $`z_j=X_j(\lambda_0)`$. Use centered spherical isometric charts at the $`z_j`$, and put $`p_0=1`$, $`p_j=D f_{\lambda_0}^j(z_0)`$ in these charts. Write $`s_i=\log|p_{i+1}/p_i|`$.

For $`T`$-almost every parameter, Theorem 1.2 with one mark on a curve gives avoidance of the critical set by this shifted orbit, its equidistribution for $`\mu=\mu_{f_{\lambda_0}}`$, and

```math
j^{-1}\log |p_j|\to L=\int\log\|f_{\lambda_0}'\|\,d\mu>0,\qquad
p_j^{-1}D_\lambda X_j(\lambda_0)\to b\ne0.
```

In particular $`z_0\in J(f_{\lambda_0})`$, since a Fatou orbit has bounded spherical derivatives of the iterates locally. Positivity is the usual Lyapunov bound for the equilibrium measure. The charts may be chosen by spherical rotations and the displayed normalized derivative takes values in a single initial tangent line.

Here are details ensuring a fixed radius for the zoom. Set $`c_0=L/4`$ and $`s_i\le B`$ with $`B>0`$. Choose $`A`$ large enough that $`B/A<c_0/2`$. Then choose $`M`$ large so the sequence

```math
w_i=s_i-A(-M-s_i)_+
```

has limiting mean greater than $`2c_0`$. Indeed the mean of the penalty without $`A`$ tends to $`\int(\max(\log\|f'\|,-M)-\log\|f'\|)\,d\mu`$ by the two limits above, and this goes to zero. Take record times $`l`$ of the partial sums of $`w_i-c_0`$. For $`0\le j<l`$,

```math
|p_j/p_l|\le e^{-c_0(l-j)},\qquad
|p_j/p_{j+1}|\le e^{M+B(l-j)/A}.
\tag{2}
```

These follow by summing from $`j`$ to $`l-1`$ and bounding all positive contributions by $`B(l-j)`$.

Let $`N=q+l`$, $`r_N=|p_l|^{-1}`$ and let $`u_j`$ denote the chart coordinate of $`X_j(\lambda_0+r_N t)`$. Write $`\delta=t/|p_l|`$. The recurrence is

```math
u_{j+1}=(p_{j+1}/p_j)u_j+b_j\delta+O((|u_j|+|\delta|)^2),
```

with uniformly bounded constants and $`b_j`$, by compactness and the chart choice. The linear solution is $`D_\lambda X_j(\lambda_0)\delta`$, bounded by $`C_0|p_j\delta|`$. For clarity, under the inductive bound $`|u_i|\le K|p_i\delta|`$ at earlier indices, the error after division by $`|p_j|`$ is bounded by

```math
C_K|\delta|^2\left(1+\sum_{i<j}|p_i|^2/|p_{i+1}|\right)
\le C'_K|\delta||t|.
```

We included the initial Taylor error, used $`\inf_i |p_i|>0`$, and summed (2). Taking $`K>C_0+1`$ and $`|t|`$ uniformly small closes the induction and keeps all points inside the charts. The final maps therefore form a normal family on that disk, and the derivative norms at zero tend to $`|b|>0`$. Pass to a subsequence and shrink the disk. Complete invariance and closedness of the Julia set give the center assertion.

## 2. The limiting potential

Write $`A_N(t)=\lambda_0+r_Nt`$. The measures

```math
T_N=d^N A_N^*T
```

have local continuous potentials converging uniformly on compact subdisks to a potential of $`\psi^*\mu`$. To see this, use a local holomorphic homogeneous lift $`\widetilde f_\lambda`$ and its escape function $`G_\lambda(Z)=\lim_j d^{-j}\log\|\widetilde f_\lambda^j(Z)\|`$. This limit is locally uniform away from $`Z=0`$ by the telescoping bound. Evaluating $`G`$ on a holomorphic lift of $`F_N`$ gives a potential of $`d^N T`$ by homogeneity and the functional equation. Choose the lifts after scaling by a single local section near the image of $`\psi`$ on a smaller disk. The limit potential is $`G_{\lambda_0}`$ evaluated on the lift of $`\psi`$.

Suppose $`dd^c v`$ has positive mass. Choose $`\lambda_0\in\operatorname{supp}T`$ as above at which the Radon–Nikodym density of $`dd^c v`$ relative to $`T`$ has positive value $`\beta`$ and is differentiated by centered balls. Then

```math
v_N=d^N v\circ A_N,\qquad
dd^c v_N\longrightarrow\beta\psi^*\mu .
```

In fact on each fixed smaller centered disk the total variation of $`dd^c v_N-\beta T_N`$ tends to zero by differentiation and the bounded masses there of $`T_N`$.

We record why one can pass to a **locally uniform** limit of the functions. The $`v_N`$ are nonnegative subharmonic and $`v_N(0)=0`$. By Jensen's formula their circular means at a fixed inner radius are bounded by the circular mean minus center value of the corresponding potentials of $`C T_N`$. Hence $`v_N`$ are bounded on smaller disks. The Riesz measures of $`v_N`$ have uniformly small local logarithmic tails:

```math
\int_{|w-z|<\rho}\log\frac{\rho}{|w-z|}\,dd^c v_N(w)=o(1)
\quad(\rho\downarrow0)
```

uniformly on compact subdisks, again by Jensen and the common modulus of continuity of the potentials of $`C T_N`$. Thus their local log potentials, with a fixed cutoff equal to one on an inner disk, are uniformly approximated by the potentials with kernel $`\log\max(|w-z|,\rho)`$. Those truncated potentials are equicontinuous for fixed $`\rho`$, and the bounded harmonic remainders are equicontinuous farther inside. This proves the compactness assertion.

Pass to a locally uniform limit $`V`$. It is nonnegative, $`dd^c V=\beta\psi^*\mu`$, and $`V=0`$ throughout $`\psi^{-1}J(f_{\lambda_0})`$, since $`v_N=0`$ on $`\operatorname{supp}T_N`$ and each neighborhood of a support point of the limit is eventually charged. Put $`f=f_{\lambda_0}`$, and on a neighborhood $`O`$ of $`\psi(0)`$ in the sphere set $`u=V\circ\psi^{-1}`$. Thus

```math
u\ge0,\qquad dd^c u=\beta\mu|_O,\qquad u|_{O\cap J(f)}=0.
\tag{3}
```


## 3. Eliminating the Fatou components

First, $`u`$ vanishes on attracting basins. Entry into a trapping neighborhood after a fixed number of further iterates persists under the convergences of parameters and marked images, so the hypothesis on $`v`$ applies before passing to the limit.

We can and do take $`\lambda_0`$ outside the countable set of exceptional parameters for persistence of parabolic cycles. Indeed for each period and root-of-unity multiplier, periodic points are roots of a holomorphic family of finite divisors. Away from a discrete set the distinct roots move locally holomorphically with constant multiplicities (use the reduced divisor), and the multiplier equation either persists or holds on a discrete set. Apply this also to the period multiplied by the order of the multiplier. Continuous potentials exclude atoms of $`T`$. For such a persistent parabolic cycle, on taking a suitable return iterate and centering at the moving point the germ has form

```math
w\mapsto w+a_\lambda w^{k+1}+O(w^{k+2}),\qquad a_{\lambda_0}\ne0,
```

with $`k`$ constant. In the coordinate $`Z=-1/(ka_\lambda w^k)`$ the update is $`Z\mapsto Z+1+O(|Z|^{-1/k})`$ uniformly, so sufficiently deep right half-planes give persistent attracting petals. Each point of a parabolic basin eventually enters one. The same finite-entry argument gives $`u=0`$ there.

By the no-wandering theorem and classification of periodic Fatou components for rational maps, only preimages of rotation domains remain, including the rotation domains themselves. We show they cannot carry (3). The argument is local and does not require boundary extension of a rotation coordinate.

For any such Fatou component $`D`$, set $`u_D=u`$ on $`D\cap O`$ and zero on $`O\setminus D`$. It is continuous subharmonic: at boundary points it vanishes and is nonnegative, and elsewhere it is harmonic. The same holds for $`u-u_D`$, by the same local argument on the Julia set and in each Fatou component. Hence

```math
0\le dd^c u_D\le\beta\mu|_O.
```

Choose $`r\ge0`$ so that $`f^r:D\to D_0`$ is proper of finite degree onto a periodic rotation domain of period $`p`$. Take $`k_j\to\infty`$ for which the rotations $`f^{pk_j}`$ on $`D_0`$ approach the identity. Then $`g_j=f^{r+pk_j}`$ tends to $`f^r`$ smoothly on compact subsets of $`D`$, and all $`g_j:D\to D_0`$ have the same degree.

Let $`\chi`$ be any nonnegative smooth cutoff compactly supported in $`O`$, and $`\sigma=\chi\,dd^c u_D`$. For smooth $`\varphi`$ on the sphere, mixing gives

```math
\lim_j\int(\varphi\circ g_j)\,d\sigma
=\sigma(O)\int\varphi\,d\mu.
\tag{4}
```

For completeness, the mixing fact here follows by applying the normalized transfer $`P^k\varphi=d^{-k}(f^k)_*\varphi`$ with local degrees to a smooth test. Its signed Laplacian has total variation $`O(d^{-k})`$. The spherical log kernel represents $`P^k\varphi`$ modulo constants, and $`\sup_w\int-\log[z,w]\,d\mu(z)<\infty`$ by continuity of the equilibrium potential, with brackets denoting chordal distance. Thus $`P^k\varphi`$ tends in $`L^1(\mu)`$ to its invariant mean. Duality from $`f^*\mu=d\mu`$ gives mixing for continuous tests by approximation, then for a bounded density against $`\mu`$ by $`L^1(\mu)`$ approximation.

But integration by parts gives a second limit:

```math
\int(\varphi\circ g_j)\,d\sigma
=\int_{D\cap O} u\, dd^c(\chi\,\varphi\circ g_j)
\longrightarrow
\int(\varphi\circ f^r)\,d\sigma .
\tag{5}
```

Indeed the gradients of $`\varphi\circ g_j`$ have bounded $`L^2(D)`$ norm and their Laplacians bounded $`L^1(D)`$ norm, by conformal change of variables with the fixed degree on $`D`$. This gives uniform total variation for the differentiated product in (5). On the support of $`\chi`$ the function $`u`$ on $`D`$ is uniformly small outside compact subsets of $`D`$, by continuity and zero boundary values. This proves (5) by smooth convergence on compacta and a second distributional integration by parts. Neither calculation introduces a boundary integral on a possibly rough Julia set.

Equations (4) and (5) give $`(f^r)_*\sigma=\sigma(O)\mu`$. For cutoffs supported sufficiently close to any given point of $`O`$ the image of the support misses part of $`J(f)`$, so this forces $`\sigma(O)=0`$. Consequently $`dd^c u_D=0`$ on $`O`$ for every such $`D`$. Since there are at most countably many components, and their zero extensions sum to $`u`$ with convergence in local $`L^1`$ by domination, $`dd^c u=0`$. This contradicts (3) at the Julia point $`\psi(0)`$, proving the boundary lemma. $`\square`$

For background on the classical Fatou classification see the discussion in [Cantat, *Dynamical degrees, entropy, and Fatou sets*](https://perso.univ-rennes1.fr/serge.cantat/Articles/survey-ctm.pdf). Theorem 1.2 cited above supplies the scaling input for arbitrary holomorphic families.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
