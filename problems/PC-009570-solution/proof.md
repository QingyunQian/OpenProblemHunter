# Prescription dependence of the Wilson-line contribution on a replicated conifold

The extra input in (4)–(7) is to open the color representation with an ordinary dual-basis cup and propagate the holonomy in the density operator. Given that input, in a fixed charge basis of eigenvalues tₐ the cap has coefficients √tₐ δₐᵦ. Tracing the complementary index yields tₐ δₐ𝚌 by the dual pairing. Sewing s copies propagates tₐ to the power s and uses the oriented loop weights once. Moving a factor into the trace instead inserts it only once and changes the moments. The closed character (3) tests the first moment only. The E-brane zigzag alone does not derive that additional color prescription.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9934#issuecomment-8115494673) discusses the limitation and motivates this revision.

There is a distinction between fixing the stack in preparing a state and fixing the total holonomy **on the cover**. With the usual composition of Wilson transports on a cut line, the anyonic entropy of the former fails the proposed test. It has an extra, explicitly $`t`$-dependent term. A Wilson insertion **in the trace** gives exactly the fixed-source gravitational answer. Below I construct both operators and specify the sewing that separates the two. The distinction persists for a single column.

I use the corrected problem statement following [challenge #7610](https://github.com/OpenRSI-Foundation/physics-commons/issues/7610), including the column convention and fixed-position derivative. The state-counting question remained open after that change.

I use the chiral topological theory and its oriented pairing throughout. This means the categorical trace analytically specialized to real $`0<q<1`$. It need not be positive. An ordinary positive density matrix on a Hilbert space with standard Hermitian conjugation would be a different question.

## 1. Specify the cut

Use the hemisphere in [Wong, (6.8)–(6.11)](https://arxiv.org/pdf/2607.03526). The line is an arc in the preparation, meeting the time slice twice. Put the two E endpoints on opposite sides of the defect, one in each disk. Each of the two complementary intervals contains one of the intersections with the line. We can regard the time slice as a meridian through the two E poles and the line as going around the sphere in angular time. For separated parallel lines use a meridian that meets each on both halves. Closing the two preparations gives the full Wilson transport. In the reduced strip there is a defect segment with **two free ends**, one on each time bank. It has traversed one full turn when contracted across the complementary interval. Cyclically sewing $`s`$ strips therefore produces one line traversing $`s`$ turns for each original line. This differs from inserting a puncture in the interior of the cap.

Write $`Q=e^{-t}`$, $`U=U_R`$, $`u_i=e^{-x_i}`$, $`X=(q^{1/2},q^{3/2},\ldots)`$ and

```math
p_n=p_n(X)=q^{n/2}/(1-q^n)=-1/[n]_q.
```

Drop the MacMahon factor, the purely inter-stack annuli and the unspecified normalization for now. We will recover the following sphere from the cut.

```math
F(t,x)=\log Z=-\sum_{n\ge1}\frac{1}{n}
\left[p_n^2 Q^n+p_n\sum_i\big(u_i^n+(Q/u_i)^n\big)\right]. \tag{1}
```

This is the convention of [Gomis and Okuda (3.21), (3.24)](https://arxiv.org/pdf/hep-th/0612190). In particular $`x_i`$ is minus the logarithm of the gauge-invariant open modulus $`u_i`$. It includes a disk period. It is neither an E balancing element nor generally zero.

## 2. Open the Wilson characters

Here are the fusion rules and normalizations used in the cut. Label the two oriented E ends by partitions $`A,B`$. Write $`a=|A|`$, $`b=|B|`$. Use oriented E loop values

```math
d_L(A)=s_A(X),\qquad d_R(B)=(-1)^b s_{B^t}(X).
\tag{2}
```

In a superscript on a partition, $`t`$ means transpose. These are the opposite chiral ribbon specializations, with the large-rank exponential absorbed into the lengths. Indeed

```math
s_A(X)=\frac{q^{a/2+\sum_i(i-1)A_i}}{\prod_{\square\in A}(1-q^{h(\square)})},
\qquad
s_A(X(q^{-1}))=(-1)^a s_{A^t}(X(q)).
```

The second formula is rational continuation. In terms of vertex labels at the ends one uses $`A,B^t`$. See [Gomis and Okuda (E.87)](https://arxiv.org/pdf/0704.3080) with two empty legs and [Wong (7.34)–(7.36)](https://arxiv.org/pdf/2607.03526). In particular the two loops on a through string give $`(-1)^a s_A(X)s_{A^t}(X)`$. Taking the chiral specialization directly on the diagrams is essential. A finite-rank entropy followed by a numerical limit would not implement (2).

The strip with an internal insertion is [Gomis and Okuda (4.39)–(4.44)](https://arxiv.org/pdf/0704.3080). In that paper's names use **(4.44)** for the brane of the question. Footnote 30 interchanges the brane names between the two papers. Equivalently apply $`\operatorname{Tr}_J V\mapsto(-1)^{|J|}\operatorname{Tr}_{J^t}V`$ to both Wilson characters in (4.40). Set relative framings to zero, $`R_5=A`$, $`R_6=B^t`$ and the inner summation label in (4.44) to $`\lambda^t`$. For $`\ell=|\lambda|`$ the closed strip is

```math
\sum_{A,B,\lambda}(-1)^{a+b+\ell}Q^b\,
s_A(X)s_{B^t}(X)
s_{A^t/\lambda^t}(U)\ s_{B/\lambda}(U^{-1}).
\tag{3}
```

To see the area dependence, write $`U=e^{-c}V`$. The two vertices carry $`e^{-ca-(t-c)b}`$ and the skew characters of $`V,V^{-1}`$ have degrees $`a-\ell,b-\ell`$. Substitution leaves precisely $`Q^b`$. This cancellation also works with half-areas and half-transports.

In q-deformed Yang–Mills language the face representations are the E Peter–Weyl labels. A Wilson character multiplying a face character branches by the tensor product rule. Cutting a character propagates its **matrix indices**. For example $`\operatorname{Tr}_J(V_1 V_2)=\sum_{ij}J(V_1)_{ij}J(V_2)_{ji}`$, and a multiplicity space is propagated by the identity. For a skew character use the actual direct sum with Littlewood–Richardson multiplicities. I choose the following half-strip space compatible with (3) before any stack character is traced. Write $`W=\mathbb C^M`$ and denote by $`N`$ with partition indices the Littlewood–Richardson coefficients. For each $`(A,B,\lambda,\alpha,\beta)`$ take the block

```math
\mathcal H_h=
V_{A,L}\otimes V_{B,R}^{\vee}
\otimes\mathbb C^{N^{A^t}_{\lambda^t\alpha}}
\otimes\mathbb C^{N^{B}_{\lambda\beta}}
\otimes \mathbb S_{\alpha}W\otimes\mathbb S_{\beta}W^* .
\tag{4}
```

Here $`h`$ abbreviates all five labels, $`\mathbb S`$ denotes a Schur functor and the $`V`$ factors are the E ribbons with orientations (2). The interval space is the sum of (4). The two fusion spaces are independent. One must sum over the same through label $`\lambda`$ on both sides of the line. It can be resolved by cutting the through lines first. Equivalently decompose the product of the three string sectors, with no through-label assumption, as in the character check below. One can use dual bases of intertwiners, so contraction of an intertwiner with its dual gives the Kronecker delta on its copy index. The cylinder propagates that index, even when the sector has multiplicity greater than one.

Take the graded trace with parity $`|\alpha|=a-\ell\bmod 2`$ on the multiplicity and Chan–Paton part in (4). Denote the combined trace by $`\tau`$. The grading and the sign of $`d_R`$ give exactly $`(-1)^{a+b+\ell}`$. This is a convenient distribution of the topological signs between parity and oriented dimensions. The Chan–Paton **color** matrix trace within each Schur functor is ordinary, as in (4.44). The case of an ungraded sign in the transfer is discussed below.

## 3. The prepared cap and its reduction

Let $`H_i`$ count the number of letters $`i`$ on $`\mathbb S_\alpha W`$ minus the number on $`\mathbb S_\beta W^*`$ (use the tableau labels before dualizing the latter). Define the two commuting operators

```math
B_0|_h=b\,1_h,\qquad G_x=\exp(-\textstyle\sum_i x_i H_i).
```

The transport in one strip is

```math
T=Q^{B_0}G_x,\qquad
T|_h=e^{-tb}\,1_{\rm E,fusion}\otimes \mathbb S_\alpha(U)\otimes\mathbb S_\beta(U^{-1}) .
\tag{5}
```

Use the diagonal color frame in the second formula. Its eigenvalues have exponents $`-t\ell-\sum_i[x_i m_i+(t-x_i)n_i]`$ for letter counts $`m_i,n_i`$. Thus each through string sees the full sphere, and the two kinds of strings with a stack endpoint see the two relative disk periods of (6.8).

More explicitly the assumed factorization of the Wilson cap is

```math
|\psi_R\rangle_{\rm cut}=\bigoplus_h
(T_h^{1/2}\otimes1)\operatorname{coev}_{\mathcal H_h},
\qquad
{}_{\rm cut}\langle\widetilde\psi_R|=\bigoplus_h
\operatorname{ev}_{\mathcal H_h}(T_h^{1/2}\otimes1)
\tag{6}
```

with the evaluation oriented to close the two interval legs. The square roots are half-period transports. The coevaluation is the E cup on the two free face ends and the ordinary dual-basis cup on each remaining index with the above parity. Use the opposite-oriented dual in the second interval. For example the E part is the double ribbon of [Wong (7.44)–(7.47)](https://arxiv.org/pdf/2607.03526) with the left and right representations now allowed to differ at a Wilson intersection. This choice applies the same matrix-element coproduct on each face up to the intersection, then inserting the two decompositions of the skew modules there. In the empty-stack case $`A=B=\lambda`$, (6) reduces to the usual two-legged Peter–Weyl cup.

Joining the complementary interval contracts the matching sectors and straightens each cup and cap to the identity. This is the ribbon zigzag relation [Wong (7.26)–(7.29)](https://arxiv.org/pdf/2607.03526), with ordinary composition on the open Wilson indices. Under this choice the reduced density is

```math
\boxed{\widehat\rho=T/Z,\qquad Z=\tau(T).} \tag{7}
```

No dimension multiplies a block of $`T`$. Loops, including the signs of (2), are evaluated **once** on taking $`\tau`$. The Wilson transport in (5) is present before that operation. Inserting $`s_\alpha(U)`$ as a scalar eigenvalue and retaining a color space as well would double count.

**Independent character check.** Equations (2), (4), (5) give (3) upon closing the strip. For fixed $`\lambda`$,

```math
\begin{aligned}
\sum_A s_A(X)s_{A^t/\lambda^t}(U)\,z^{a-\ell}
 &=s_\lambda(X)\prod_{j,i}(1+zX_j u_i),\\
\sum_B s_{B^t}(X)s_{B/\lambda}(U^{-1})\,w^{b-\ell}
 &=s_{\lambda^t}(X)\prod_{j,i}(1+wX_j/u_i).
\end{aligned}
```

For instance expand the first skew character, transpose the two input partitions in the product rule, and sum $`\sum_\alpha z^{|\alpha|} s_{\alpha^t}(X)s_\alpha(U)`$ by dual Cauchy. The second identity follows by the same rule with $`\lambda^t`$. Use $`z=-1,w=-Q`$ and sum $`(-Q)^\ell s_\lambda(X)s_{\lambda^t}(X)`$. This gives

```math
Z=\prod_{j,k}(1-QX_jX_k)
   \prod_{j,i}(1-X_j u_i)(1-Q X_j/u_i), \tag{8}
```

hence (1). Equivalently these are exterior-algebra supercharacters of strings between the two endpoint alphabets, between the left end and the stack, and between the right end and the dual stack. Decomposing these three exterior algebras by dual Cauchy before fusing the E indices gives precisely the above multiplicities. This check also shows absolute convergence by replacing all minus signs in the products by plus signs. The bound is locally uniform with moments of the degrees for $`t>x_1`$ and $`x_M>0`$.

## 4. Fixed state versus fixed total source

For (7) one can either take the logarithm in each tableau component or multiply the actual operators. For real $`s`$ near one,

```math
\tau(\widehat\rho^s)=\exp(F(st,sx)-sF(t,x)),
\qquad
S_{\rm cut}=-\tau(\widehat\rho\log\widehat\rho)
=(1-t\partial_t-\textstyle\sum_i x_i\partial_{x_i})F.
\tag{9}
```

The grouping and the logarithm here are fixed by (5). No interpolation from an arbitrary integer sequence is needed. The analytic expression $`sx`$ need not itself describe a new allowed Young diagram. The $`s`$-fold line in the original representation has eigenvalues $`u_i^s`$, by concatenation. In particular (9) does **not** change $`g_s`$ or vary the input diagram while preparing the individual copies.

For comparison, perform the derivative in the question literally, holding all $`x_i`$ fixed. Up to the pure annulus and other omitted terms one obtains

```math
\begin{aligned}
S_{\rm GH}^{(0)}&=-\sum_{n\ge1}p_n^2 Q^n(1+nt)/n,\\
\Delta S_{\rm GH}
 &=-\sum_{n,i}\frac{p_n}{n}\left[e^{-nx_i}+(1+nt)e^{-n(t-x_i)}\right],\\
\Delta S_{\rm cut}
 &=-\sum_{n,i}\frac{p_n}{n}\left[(1+nx_i)e^{-nx_i}
 +(1+n(t-x_i))e^{-n(t-x_i)}\right].
\end{aligned}
\tag{10}
```

The no-stack term in (9) is the same $`S_{\rm GH}^{(0)}`$. Equation (10) uses the given partition function directly, including the undifferentiated disk terms.

Consequently, modulo an additive function independent of $`t`$,

```math
\boxed{
S_{\rm cut}-S_{\rm GH}
\equiv \sum_{n\ge1,i} x_i p_n e^{-n(t-x_i)} .
}
\tag{11}
```

The omitted difference from the left disk is $`-\sum_{n,i}x_i p_n e^{-nx_i}`$. The right side of (11) has strictly negative $`t`$ derivative for **every** nonempty stack. In particular a single column of height $`k`$ gives $`x=g_s(k+1/2)`$ and remainder

```math
x\sum_{j\ge1}\frac{q^{j-1/2} e^{-(t-x)}}{1-q^{j-1/2}e^{-(t-x)}}.
```

At $`t=2x`$ the two disk contributions to the difference cancel at a point. Their derivatives do not cancel. This explains the equal single-column entries in the example in [output.txt](output.txt). At fixed $`q,k`$ the discrepancy modulo constants also varies strictly along the allowed discrete sequence $`N\ge k`$.

## 5. How to get precisely the proposed equality

There is a second, useful construction. Impose the **total** open modulus as boundary data once around each connected replicated line. Equivalently use charge-preserving interval observables and a Wilson-weighted closure

```math
\tau_x(\mathcal O)=\tau(G_x\mathcal O),\qquad
\widehat\rho_x=Q^{B_0}/Z.
\tag{12}
```

One can use the direct sum of the $`H_i`$ weight blocks. The insertion is then central for these observables, so the color trace is cyclic on this algebra. On the E ribbons the same quantum trace is understood. In a cup description use $`Q^{B_0/2}`$ in (6) and the Wilson-weighted closure in place of the ordinary color closure. In a basis of fixed charges this is a weighted sum of the usual block traces. It implements the prescription of attaching the fixed holonomy after the sewing. Then

```math
\tau_x(\widehat\rho_x\mathcal O)=\tau(\widehat\rho\mathcal O),\qquad
\tau_x(\widehat\rho_x^s)=\frac{Z(st,x)}{Z(t,x)^s},
\qquad
-\tau_x(\widehat\rho_x\log\widehat\rho_x)=(1-t\partial_t)F .
\tag{13}
```

Thus one-sheet measurements of these observables can agree exactly even though the entropy changes with the reference trace. A direct realization on the cover divides the fixed logarithmic period into $`s`$ equal pieces before sewing. Multiplying $`s`$ copies each containing the original transport does not implement that boundary condition.

This closure has a representation-theoretic interpretation. Sum out the left disks in (3), divide by their factor $`Z_L=\prod_{j,i}(1-X_j u_i)`$, and use Schur branching on $`B`$ to get

```math
Z/Z_L=\sum_B(-Q)^b s_{B^t}(X)s_B(Y_R),\qquad
Y_R=X\cup U^{-1}
=\left(q^{j-1/2-M-R^t_j}\right)_{j\ge1}.
\tag{14}
```

In the last formula extend the column heights by zero. The first $`M`$ letters are precisely $`u_i^{-1}`$. This is the shifted Weyl specialization of the Wilson line. In the closed, fixed-source calculation this replaces one cap's character once, independent of replica index. It is consistent with the solid-torus interpretation of the discrete holonomy in [Wong Section 6.1](https://arxiv.org/pdf/2607.03526). Equation (14) alone does not dictate how to open the Wilson line. Even the padded empty diagram changes the alphabet to $`q^{-M}X`$, which can absorb a shift of the area on a single sphere. This shift cannot be moved between an area Hamiltonian and a trace while preserving all replicas without specifying what is held fixed.

Several convention checks are helpful.

* If a fixed part $`d_i`$ of each logarithmic holonomy is assigned to the closure, take $`\tau_d`$ and $`T_d=Q^{B_0}G_{x-d}`$. Formula (9) then uses $`F(st,d+s(x-d))`$. The $`x_i`$ multiplying each summand in (11) becomes $`x_i-d_i`$. For example one might keep a Weyl shift in a quantum color trace. Even keeping the entire $`g_s/2`$ shift for one column still leaves $`g_s k`$ for $`k>0`$. For all distinct $`x_i`$ the discrepancy is constant only if $`d_i=x_i`$ for every $`i`$, by comparing the first $`M`$ coefficients of $`Q^n`$ and inverting the Vandermonde matrix in $`e^{x_i}`$. An arbitrary extra diagonal source is not a universal balancing element on a nonabelian color algebra. Two pivots implementing the same squared antipode must differ by a central element. This is why (12) specifies the algebra.
* Alternatively put $`(-1)^{|\alpha|}`$ in (5) with ungraded color contraction and choose the logarithm by continuing a phase per left-disk box. The extra entropy term is proportional to the signed mean of $`|\alpha|`$. By the first character identity, its generating variable enters only $`Z_L`$, so this ambiguity is independent of $`t`$. The right-loop orientation is kept as in (2).
* The purely inter-stack factor $`\prod_{i<j}(1-u_i/u_j)`$ can be included as independent odd modes of weights $`u_i/u_j`$. It and $`M(q)`$ contribute only $`t`$-independent terms in either prescription. Scalar conventions in a normalized state cancel. The comparison does not use a proposed absolute entropy for the omitted sector.

In short, the E shrinking and zigzag rules fix the E closures. They do not turn the open modulus in an extended Wilson transport into an additional trace measure. For comparison, an insertion in the evolution can be seen directly in the reduced operator even for a framing twist in [Wong (7.52)–(7.53)](https://arxiv.org/pdf/2607.03526). With ordinary Wilson composition the answer is (7)–(11). **Exact matching holds with the fixed-total-source trace (12)**, a choice that must be stated when identifying the gravitational replica with string entanglement.

## Checks

[check.py](check.py) uses rational principal specializations and enumerates horizontal strips of the two skew characters. It compares (3) with the independent power-sum exponential (1) through degrees four separately in through, left and right strings. First derivatives are taken by rational jets in units of $`\log\sqrt q`$ at $`s=1,2,3`$ for each convention. The five tests include the empty stack, a single column, a nonrectangular diagram reaching the rank bound, a rectangle and a padded empty diagram. The program also tests the collapsed character formula and checks (11) by finite differences, including a fourteen-column example. These checks concern the algebra and signs. The choice of boundary condition is an input to sewing.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
