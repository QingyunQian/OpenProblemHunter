# Two counterexamples with a common positive lower bound on the gap

This supplement separates the role of the gap from that of the microscopic Hilbert space and the on-site charges. The [first constructions](proof.md) keep both of the latter bounded while allowing small gaps. Here the gap is at least $`1/4`$, the range, the number of terms at a site and each local interaction norm are uniformly bounded, and the bulk is trivial. We give two different families.

* For $`J`$, each local dimension is finite and the maximum grows across the family. The supremum of CMI over endpoints at distance at least $`s`$ with arbitrary conditioning is at most $`C e^{-c s^2}`$ for $`s`$ larger than a fixed constant, uniformly in the model. At measuring radii tending to infinity, $`J`$ can even diverge.
* For $`\Sigma`$, local dimensions stay bounded. The maximum integer charge at a site grows. Both CMI and instantaneous modular Markov defects have uniform Gaussian envelopes at large separation, and tend to zero in the sequence even on unseparated triples. The measured $`\Sigma`$ can diverge as well.

The point of these examples is the **uniformity** of the gap and the large-buffer envelopes. We make no claim of a counterexample with simultaneous bounds on the gap from below, interaction scales from above, site dimension and site charge. Nor is either family one fixed Hamiltonian. We use natural logs and the conventions

```math
J=i\langle[K_{AB},K_{BC}]\rangle,\qquad
 \Sigma=(i/2)\langle[K_{AB},Q_{BC}^2]\rangle
```

of [Li, Lin, McGreevy and Shi](https://arxiv.org/abs/2408.10306). All logarithms act on the support when applied to the state.

## 1. The same propagation problem for any number of labels

Put one small cluster of three sites near the three-sector junction, one site in each of $`A,B,C`$. Run a line of $`n`$ sites from the cluster along the interior of $`B`$ with only the last site outside the disk, in $`D`$. For example use a vertical ray, a disk of radius $`n+3/2`$ centered at zero, and line sites at heights $`3,\ldots,n+2`$. The top sector points up with opening $`120^\circ`$. The three cluster sites may be $`(-2,0),(0,1),(2,0)`$ with sectors ordered accordingly. All unused spins have independent product penalties.

A line site is empty, denoted 0, or has one of $`m`$ labels. In the cluster take orthonormal states $`U,V_1,\ldots,V_m`$. Put

```math
H_0=I-|U\rangle\langle U|+\sum_{j=1}^n N_j
 -\frac14\sum_{j=1}^{n-1}\sum_{i=1}^m
 \big(|i0\rangle\langle0i|+|0i\rangle\langle i0|\big)_{j,j+1},
```

where $`N_j`$ projects onto the nonempty space. The label sum on a bond has norm one before the factor $`1/4`$, since it is a direct sum of swaps and zero. In absolute operator value it is bounded by $`N_j+N_{j+1}`$. Thus $`H_0`$ has a unique ground state $`U`$ with empty line and gap at least $`1/2`$, even allowing multiple markers. Add the single interaction at the cluster and site 1

```math
-g\big(|U,0\rangle\langle\Phi|+|\Phi\rangle\langle U,0|\big),
 \qquad
 \Phi=m^{-1/2}\sum_i |V_i,i\rangle,\qquad g=e^{-n^2}.
```

For $`n\ge2`$ its norm is less than $`1/8`$. The variational eigenvalue bound gives a unique ground state and gap at least $`1/4`$ throughout turning it on. The model is supported on a finite region plus product penalties. Reversing the perturbation and removing the hopping leaves isolated terms, and the cluster can be disentangled within its finite support (within its charge sector when relevant). Thus the physical transport responses vanish. These arguments also give uniqueness and the gap on the plane. One can pad local spaces to the maximum dimension of each model by penalizing unused states, or use independent spectator factors.

Write $`|i_j\rangle`$ for the line with just label $`i`$ at site $`j`$, and $`|0\rangle`$ for the empty line. The exact ground state is

```math
|\Psi\rangle=a_0 |U,0\rangle+
 \sum_{j=1}^n a_j m^{-1/2}\sum_{i=1}^m |V_i,i_j\rangle .
 \tag{1}
```

Indeed the indicated $`n+1`$ vectors (with the normalized label sums) span an invariant space containing the unperturbed ground state. Its orthogonal complement has energy at least $`1/2-g`$. On the space, the diagonal of the matrix is $`0,2,\ldots,2`$, its first off-diagonal link is $`-g`$ and every other link is $`-1/4`$. Its ground energy $`E`$ is in $`[-g,0)`$, and the amplitudes can be taken positive. Most importantly **they do not depend on the number of labels**.

Let $`p=a_n^2`$ and $`q=\sum_{j=1}^n a_j^2`$. For the adjacency matrix $`A_n`$ of the line on $`n`$ sites,

```math
(a_1,\ldots,a_n)^\top
 =ga_0\big((2-E)I-A_n/4\big)^{-1}e_1 .
```

The norm of the inverse is at most $`2/3`$. The Neumann term for the path of length $`n-1`$ lower bounds the last component. Hence

```math
0<p\le q\le g^2,\qquad
 \sqrt p\ge a_0g\,4\,12^{-n},\qquad a_0\ge1/2 .
 \tag{2}
```

In particular $`q p^{-3/4}`$ is at most $`C e^{-c n^2}`$ for absolute constants. In (1) one can combine the first $`n-1`$ line sites into one inside register with orthogonal label states, retaining the empty state. The same compression works on any chosen subset of the line, using the normalized profile of the $`a_j`$ on that subset for each label.

## 2. The modular commutator

### 2.1. Root states and a uniform CMI bound

At each cluster site put $`m`$ qubits. For each triple, use the one-excitation basis $`100,010,001`$ and write

```math
u=(1,1,1)/\sqrt3,\quad v=(1,\omega,\omega^2)/\sqrt3,\quad
 \omega=e^{2\pi i/3}.
```

Set $`U=u^{\otimes m}`$ and $`V_i`$ equal to this product with just factor $`i`$ replaced by $`v`$. These states are orthonormal. Choose

```math
m=\left\lceil\exp(p^{-3/4})\right\rceil ,
```

which is well-defined without an implicit equation by Section 1. The construction uses a single marker correlated with the changed triple.

A line subsystem has weight at most $`q`$ on its nonempty space of occupied support dimension at most $`m`$, by (1). Its entropy is bounded by $`h(q)+q\log m`$, with $`h`$ binary entropy. For any triple with the two endpoints farther apart than the cluster diameter, one endpoint can meet only line sites and spectators. Hence the CMI is at most

```math
2(h(q)+q\log m)\le C e^{-c n^2}.
 \tag{3}
```

This uses $`I(S:T\mid R)\le 2\min\{S(\rho_S),S(\rho_T)\}`$ for arbitrary conditioning. For separations greater than $`n+O(1)`$ the CMI vanishes identically, since one endpoint sees only a product. Combining these bounds gives the claimed common envelope as a function of separation. This covers also the pure-state complementary CMI used in A1.

### 2.2. Conditional blocks of the two logarithms

The logarithms of the cluster densities can have extensive scalar parts. We remove their contributions **exactly**. In the expectation defining $`J`$ we may replace the modular vectors by

```math
X=(K_{AB}-K_C)|\Psi\rangle,\qquad Y=(K_{BC}-K_A)|\Psi\rangle .
 \tag{4}
```

Indeed the expectation of a commutator of a modular Hamiltonian with an operator on its own region vanishes by cyclicity, and $`K_A,K_C`$ commute. Thus $`J=-2\operatorname{Im}\langle X,Y\rangle`$.

For $`AB`$ split according to the binary string $`c`$ at $`C`$. In the cluster the positions $`c_i=1`$ give $`00`$ on $`AB`$ and $`c_i=0`$ give a one-excitation pair. Thus distinct strings have orthogonal supports on $`AB`$, even including the line. If $`k`$ entries are zero the weight of this block is

```math
\pi_c=(1/3)^{m-k}(2/3)^k.
```

The $`C`$ marginal is diagonal with these same weights. In (4) the first vector therefore uses just the negative logarithm of the **normalized** block $`D_c`$ acting on the corresponding amplitude. The second vector has the analogous description using the $`A`$ string.

In a fixed $`AB`$ block call its normalized cluster product $`u_c`$ (a plus state on every one-excitation pair) and the changed products $`v_{i,c}`$. At a position with $`c_i=1`$, $`v_{i,c}`$ is a phase times $`u_c`$. At the other positions

```math
v_{i,c}=\alpha u_c+\gamma e_i,\quad
 \alpha=(1+\omega)/2,\quad \gamma=(1-\omega)/2,\quad |\gamma|^2=3/4,
```

where $`e_i`$ uses a minus instead of a plus at pair $`i`$ and the other pairs are unchanged. These $`e_i`$ are orthonormal and orthogonal to $`u_c`$. With the compressed inside line register (label states denoted by $`i`$),

```math
\begin{aligned}
 D_c&=|w_c\rangle\langle w_c|+\frac p m\sum_i |v_{i,c},0\rangle\langle v_{i,c},0|,\\
 w_c&=a_0|u_c,0\rangle+\sqrt{(q-p)/m}\sum_i |v_{i,c},i\rangle .
 \end{aligned}
 \tag{5}
```

Here $`\|w_c\|^2=1-p`$.

Let $`E_c`$ project onto the vectors $`\sum_{i:c_i=0}x_i|e_i,0\rangle`$ with $`\sum x_i=0`$, taking the zero space for $`k<2`$. On this space $`D_c`$ is the scalar $`3p/(4m)`$ by (5). Outside it the rank is at most three. Indeed the range there is contained in the span of $`w_c,|u_c,0\rangle`$ and $`\sum_i|e_i,0\rangle`$ over active pairs. One eigenvalue is at least $`1-p`$, so each other eigenvalue on that remainder is at most $`p`$. The same description holds for $`BC`$ with its cyclically shifted phases and the same minus directions.

Assemble these projections as $`E_{AB}`$ and $`E_{BC}`$. Since $`x\log^2 x`$ increases for $`0<x<e^{-2}`$, the squared norm from the remaining eigenvalues is $`O(p\log^2 p)`$ in each normalized block, uniformly even when $`m`$ grows. After averaging with the block weights we have, for $`L=\log(4m/(3p))`$,

```math
X=L E_{AB}|\Psi\rangle+O_{\rm norm}(\sqrt p\log(1/p)),\qquad
 Y=L E_{BC}|\Psi\rangle+O_{\rm norm}(\sqrt p\log(1/p)).
 \tag{6}
```


### 2.3. The coefficient of the growing term

Let $`P_{AB}`$ and $`P_{BC}`$ be the analogous projections before imposing the zero-sum constraint. The one removed direction in a block is orthogonal to $`w_c`$ and has weight $`3p/(4m)`$ when $`k>0`$, by evaluating (5) in the uniform unit vector of the single-minus space. Consequently

```math
\|(P_{AB}-E_{AB})\Psi\|^2,\ \|(P_{BC}-E_{BC})\Psi\|^2
 \le 3p/(4m).
```

Both $`P`$ projections kill the inside-marker components and the all-$`u`$ vacuum. On the endpoint component of label $`i`$, they project just the changed triple by the rank-one projections $`P,R`$ onto $`(1,-1,0)/\sqrt2,(0,1,-1)/\sqrt2`$ respectively. This follows by resolving the untouched triples into plus pairs and $`00`$. The endpoint labels are orthogonal, so

```math
-2\operatorname{Im}\langle P_{AB}\Psi,P_{BC}\Psi\rangle
 =p\big(-2\operatorname{Im}\langle Pv,Rv\rangle\big)=p\sqrt3/4.
```

Each projected vector has norm at most $`\sqrt p`$. Since $`\log(1/p)=o(L)`$ and $`m\to\infty`$, (6) gives

```math
J=(\sqrt3/4+o(1))\,p L^2
   \sim(\sqrt3/4)p^{-1/2}.
 \tag{7}
```

In particular the error diverges despite (3). Alternatively $`\log m\sim p^{-1/2}`$ gives limit $`\sqrt3/4`$ with the same common CMI envelope.

## 3. The charge estimator

Here $`m=2`$ and there is one occupation qubit per cluster site. Choose

```math
U=|110\rangle,\quad
 V_1=(|101\rangle+|011\rangle)/\sqrt2,\quad
 V_2=(|100\rangle+i|010\rangle)/\sqrt2.
```

First use charge one per occupied cluster site, zero for the empty line state or label 1, and one for label 2. The whole Hamiltonian preserves charge and the ground state has total charge two. Multiply these integer charges by $`M`$ and include a decoupled charge-one spectator qubit with vacuum ground state to keep a faithful action of period $`2\pi`$. The symmetry and all gap estimates persist. The cluster state $`U`$ is already a product state.

On **any** cut, (1) has Schmidt rank bounded by an absolute constant. Each delocalized marker of one species splits into at most two product terms across a cut, and the three-spin vectors have bounded rank. The overlap with the product vacuum configuration $`|U,0\rangle`$ is $`\sqrt{1-q}`$. Thus every subsystem has entropy $`O(q\log(1/q))`$ and modular-vector norm $`O(\sqrt q\log(1/q))`$, by the eigenvalue bounds used in (6). All CMIs and the norms of

```math
(K_{ST}+K_{TR}-K_T-K_{STR})|\Psi\rangle
```

therefore tend to zero even with arbitrary regions. For a shield wider than the diameter of the active set one endpoint is a pure product factor and these quantities are exactly zero. Otherwise the diameter is at most $`n+O(1)`$ and (2) gives the asserted common Gaussian bounds.

For clarity compute $`\Sigma`$ first in units of the unscaled charge. Write $`Q_A,Q_B,Q_C,Q_D`$ for those regional charges, including any interior marker in $`Q_B`$. We have

```math
\frac i2\langle[K_{AB},Q_{BC}^2]\rangle
 =i\langle[K_{AB},Q_B]Q_C\rangle
 =-i\langle[K_{AB},Q_B]Q_D\rangle .
 \tag{8}
```

In the first equality the $`Q_B^2`$ expectation vanishes by cyclicity and $`Q_C^2`$ commutes. For the second equality use the total charge eigenvalue, $`[K_{AB},Q_{AB}]=0`$ by symmetry, and cyclicity for the $`Q_{AB}`$ term.

Now $`Q_D`$ selects only label 2 at the endpoint. It remains to evaluate $`K_{AB}`$ in the charge-one block with empty inside line and cluster basis $`10,01`$ on $`AB`$. The block of the density on these two vectors is

```math
B=\frac p4\begin{pmatrix}2&1-i\\1+i&2\end{pmatrix}.
```

It has no off-block couplings. Indeed the endpoint terms have $`D`$ occupied and are orthogonal there to all terms with marker inside or vacuum. The latter contribute no amplitude in this two-vector space, since they have an inside marker or the cluster $`AB`$ bits $`11`$. Thus the required matrix is exactly $`-\log B`$. For

```math
\lambda_\pm=p(2\pm\sqrt2)/4,\qquad
 h_*=\frac{\log(\lambda_+/\lambda_-)}{\lambda_+-\lambda_-}
```

this matrix is scalar minus $`h_*B`$. The selected vector in (8) is $`\sqrt p(1,i)/2`$ and $`Q_B`$ acts as $`\operatorname{diag}(0,1)`$. Substitution gives $`-h_*p^2/8`$. Restoring the charge scale yields

```math
\Sigma=-\frac{M^2p}{4\sqrt2}\log\frac{2+\sqrt2}{2-\sqrt2}.
 \tag{9}
```

The spectator is in its zero-charge state. Taking $`M=\lceil p^{-1}\rceil`$ gives divergence, or $`M=\lceil p^{-1/2}\rceil`$ gives a fixed nonzero limiting value.

## 4. Checks and interpretation

In the $`J`$ construction $`m`$ counts labels and triples at the same three sites. It is finite for each Hamiltonian, with site dimension $`2^m`$ at the cluster. The marker has only one excitation in the ground state, which is why the inequality on the full multi-excitation space in Section 1 is needed. In the charge construction the Hilbert spaces can be fixed from the start. The charge representation varies. Neither growth is needed in [the alternative construction with a nonuniform gap](proof.md).

[emitter.py](emitter.py) uses NumPy to compare the full root-and-line Hamiltonian (including additional markers) to the scalar propagation problem, to evaluate the two singular-value transforms in (4), and to check the contrast projections and (9) on small systems. It uses $`g=0.1`$ and small independent choices of $`m`$ for numerical conditioning. The asymptotic parameter choices and estimates are analytic.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
