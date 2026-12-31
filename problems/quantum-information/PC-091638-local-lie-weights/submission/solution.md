# PC-91638 · Two polynomial-time regimes for fermionic cohomology on three consecutive modes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is finding a supersymmetric zero mode still quantum-computationally hard when the supercharge acts on three consecutive fermionic modes?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/)

**Partial result**

The cubic charge defines a twisted Lie differential. If the stable term of the lower central series is abelian, a local generalized-weight test and a bounded-width dynamic program decide all zero-mode degrees in deterministic polynomial time. The algebraic promise itself can be tested in polynomial time, even for binary-encoded dyadic exponents. Separately, diagonal grading by physical modes with nonzero weights on every other mode splits the width-three matter brackets into runs of size at most four. This covers the nonabelian matter construction of Wang Eq. (32) whenever it fits this window.

Neither regime is imposed in the question. The result rules out hardness reductions confined to either regime unless QMA₁ is contained in P. The general three-mode hardness question stays open. The algorithm decides vanishing, without an estimate of the smallest positive eigenvalue.

### 1. Statement

There is a deterministic polynomial-time algorithm for the zero-mode question in each of the following regimes.

* **A.** In the Lie algebra associated to the input as below, the stable term of the lower central series is abelian. This includes all metabelian Lie algebras and all nilpotent Lie algebras. The algorithm can recognize the regime. The proof works for every fixed window length at cubic order.
* **B.** The physical basis splits into commuting grading modes and matter modes. The grading modes act diagonally on the matter, every matter mode has nonzero joint weight, and the matter span is an ideal. Here the window has length three. This covers in particular every placement of Wang's Eq. (32) brackets [1] satisfying the locality in the question. It permits a nonabelian stable term.

Both algorithms use the exact coefficient convention of the question. They decide all allowed degrees at once, even without a gap promise. In particular, a hardness reduction confined to either class would imply $\mathrm{QMA}_1\subseteq\mathrm P$. No restriction of these kinds appears in the original problem.

### 2. The complex and a nilpotent-module fact

Following [1, Eq. (31)], use the canonical anticommutation relations to normal order
$$
 D=\sum_j\alpha_j a_j^\dagger-
    \sum_{i<j,k} f^k_{ij} a_i^\dagger a_j^\dagger a_k .
$$
Define $[e_i,e_j]=\sum_k f^k_{ij} e_k$ for $i<j$ and extend by skew symmetry. Creation is exterior multiplication by the dual basis, annihilation contraction. The cubic part is the graded derivation $d$ sending a one-form $u$ to $(x,y)\mapsto-u([x,y])$. The linear part is multiplication by $\alpha$. Applying $D^2$ to the unit gives $d\alpha=0$. Applying it next to one-forms gives Jacobi. Thus this is the ordinary Chevalley–Eilenberg complex of a complex Lie algebra $\mathfrak g$ with coefficients in the character $\alpha$. In finite dimensions its cohomology at degree $r$ identifies with $\ker D\cap\ker D^\dagger$ there by taking the orthogonal complement to the preceding image inside the kernel. This is exactly the zero eigenspace of the specified Hamiltonian.

Use the following elementary version of nilpotent Lie algebra cohomology [2]. Let $\mathfrak h$ be nilpotent and let $V$ be a finite-dimensional complex module. It decomposes into simultaneous generalized weight spaces $V_\lambda$, meaning that every $x$ acts there as $\lambda(x)I$ plus a nilpotent. For a nonzero such space,
$$
 H^j(\mathfrak h,V_\lambda)\ne0
 \quad\Longleftrightarrow\quad
 \lambda=0\ \text{and}\ 0\le j\le\dim\mathfrak h. \tag{1}
$$

To recall the decomposition, for any fixed $x$ its generalized eigenspaces are invariant under every $y$. Repeatedly commuting the shifted action of $x$ past the action of $y$ leaves iterated brackets $\operatorname{ad}(x)^s y$ that vanish for large $s$. Split successively for a basis. On each resulting invariant summand the actions can be simultaneously upper triangularized by Lie's theorem, and the diagonal entries coincide for each basis element, hence for the entire algebra. They define a character.

For a nonzero weight choose $x$ with $\lambda(x)\ne0$. The cochain Lie derivative $d\iota_x+\iota_xd$ is invertible, since it is the sum of the action on coefficients and the induced action on exterior powers of the dual. The latter is nilpotent and acts on a different factor. The displayed identity follows by expanding the differential. The derivative commutes with $d$, so composing its inverse with the contraction gives a contracting homotopy.

For weight zero, induct on dimension, starting at dimension zero. Take a codimension-one ideal $\mathfrak b$ containing the commutator and a complementary element $x$. Cochains split into cochains on $\mathfrak b$ and those multiplied by the one-form dual to $x$. The differential in this splitting is
$$
 (u,v)\longmapsto(d_{\mathfrak b}u,\ \mathcal L_xu-d_{\mathfrak b}v).
$$
Thus degree $j$ cohomology maps onto the kernel of $\mathcal L_x$ on $H^j(\mathfrak b,V)$ with kernel the cokernel on $H^{j-1}(\mathfrak b,V)$. This follows directly by lifting a closed $u$ with $\mathcal L_xu$ exact. The induced derivative is nilpotent as above. Its kernel and cokernel are nonzero whenever the corresponding space is nonzero. This gives every degree by induction.

### 3. Regime A reduces to local weights

Write $\mathfrak g_1=\mathfrak g$, $\mathfrak g_{i+1}=[\mathfrak g,\mathfrak g_i]$, and $W$ for the eventual stable subspace. Suppose $[W,W]=0$. Then $\mathfrak h=\mathfrak g/W$ is nilpotent and acts on $W$ by brackets with any lifts. Write
$$
 W=\bigoplus_{\lambda\ne0} W_\lambda,\qquad d_\lambda=\dim W_\lambda .
$$
There is no zero summand. On one, all action matrices would be strictly upper triangular in a common basis, so their images could not span that summand, contradicting $[\mathfrak g,W]=W$.

The extension splits. Indeed for any linear section $s$ the defect $[s(x),s(y)]-s([x,y])$ is a two-cocycle with coefficients in $W$ by Jacobi. It is a coboundary by (1). Subtract the corresponding one-cochain from $s$ to obtain a Lie section, using $[W,W]=0$. The twist $\alpha$ vanishes on $W$. In the resulting semidirect product split the cochains by their number $q$ of arguments in $W$. Since $W$ is abelian and the section closed under brackets, the differential at fixed $q$ is the $\mathfrak h$ differential with coefficients in $\Lambda^q W^*\otimes\mathbb C_\alpha$. Using the induced Lie action on exterior products of a triangular basis, its weights are exactly
$$
 \alpha-\sum_\lambda n_\lambda\lambda,\qquad
 0\le n_\lambda\le d_\lambda,\quad \sum_\lambda n_\lambda=q,
$$
where the $n_\lambda$ are integers. Each such exterior summand is nonzero. It follows from (1) that the answer is YES exactly when
$$
 \sum_\lambda n_\lambda\lambda=\alpha,\qquad
 0\le r-\sum_\lambda n_\lambda\le M-\sum_\lambda d_\lambda. \tag{2}
$$
Weights are pulled back to $\mathfrak g$ in this test. We do not construct the section or any exterior-power matrix in the algorithm.

Put $A_i=\operatorname{ad}(e_i)$. Its only possibly nonzero rows and columns are in $[i-2,i+2]$, truncated to the chain. This is the crucial geometric restriction. Every nonzero coordinate $\lambda_i$ of a weight is a nonzero eigenvalue of that at-most-five-dimensional matrix. Since $A_i$ is invertible on $W_\lambda$ when $\lambda_i\ne0$, $W_\lambda$ is contained in this coordinate window. Consequently any two nonzero coordinates of the same weight are at distance at most four, and the total multiplicity of the weights nonzero at any one coordinate is at most five.

Thus (2) is a bounded-width dynamic program. Give each weight an integer variable in $[0,d_\lambda]$, and process coordinates from left to right. Introduce a variable at its first nonzero coordinate, checking the equality at the current coordinate using variables already introduced. Forget a variable after its last nonzero coordinate and add its value once to a running sum. Keep every possible sum in $[0,M]$ for each assignment to the current variables. At most a constant number of variables are live, since each was introduced within four positions and at most five are introduced per position. The final sums give all degrees by (2).

### 4. Finding the weights and recognizing regime A

This step avoids global exact elimination on a matrix with widely separated denominator exponents.

For each $i$ list the distinct nonzero eigenvalues of its local matrix, in lexicographic order on real and imaginary parts. Enumerate candidate nonzero tuples $\lambda$ with support in an interval of length five and coordinates chosen from these lists or zero. Enumerate each once by its first nonzero coordinate. Form
$$
 U_\lambda=\bigcap_i\ker(A_i-\lambda_i I)^5 .
$$
These are constant-size computations. Indeed a nonzero coordinate already confines every candidate vector to one five-site window, and all $A_j$ supported away from it annihilate such vectors. There are $O(M)$ candidates. Discard zero spaces. Under regime A the surviving spaces are precisely $W_\lambda$. On the nilpotent quotient each $A_i$ acts nilpotently, so every vector in a surviving space maps to zero in the quotient by its nonzero coordinate. On $W$ the previous generalized-weight decomposition then gives the assertion. Exponent five suffices since $A_i$ is zero off its five-dimensional coordinate block.

For recognition on unrestricted input make these further checks:

1. Verify $A_i U_\lambda\subseteq U_\lambda$ for all $i,\lambda$, and $[U_\lambda,U_\mu]=0$ for every pair, including equal tuples. Verify that for each $i$ the sum of dimensions over tuples with $\lambda_i\ne0$ equals the dimension of the nonzero generalized eigenspaces of $A_i$.
2. Verify for all $i,j$ that
$$
 \operatorname{Tr} A_i A_j
 =\sum_\lambda (\dim U_\lambda)\lambda_i\lambda_j . \tag{3}
$$

Necessity follows from triangularization on $W$ and nilpotence on the quotient. Conversely the $U_\lambda$ are in direct sum even before imposing the checks. In any linear relation separate the terms by the generalized eigenvalue of one $A_i$, obtaining separate relations for each eigenvalue. Repeat for each coordinate. Let $U$ be their sum. The first check makes it an abelian ideal, and each $A_i$ on the quotient is nilpotent. Every $U_\lambda$ has dimension at most five. On this space each $A_i$ has its indicated single eigenvalue, but separate single eigenvalues alone would not justify the trace of a product. For this reason additionally check the actual identity
$$
 \operatorname{Tr}((A_i|_{U_\lambda})(A_j|_{U_\lambda}))
       =(\dim U_\lambda)\lambda_i\lambda_j \tag{4}
$$
for every tuple and pair. It is necessary by simultaneous triangularization in regime A. Checks (3) and (4) give zero Killing form on the quotient, hence solvability by Cartan's criterion [3]. Its adjoint maps are simultaneously upper triangular by Lie's theorem. The spanning generators are nilpotent there, so they are strictly upper triangular in that same basis. Products of sufficiently many vanish, giving a nilpotent quotient. Therefore $W\subseteq U$. Conversely each $U_\lambda$ is carried onto itself by at least one $A_i$, hence lies in every lower central term. This proves recognition.

All trace checks are local. In (3) only constantly many candidates can have a nonzero contribution for fixed $i$, and the left side is computed directly in physical coordinates. In (4) both maps on $U_\lambda$ can be restricted using a local basis. The argument with radius two replaced by any fixed window radius changes only the constants.

### 5. Regime B and the width of the known encoding

Let the grading modes span $\mathfrak a$, acting diagonally on a matter ideal $\mathfrak n$ with nonzero weights $\lambda_j$ on all its physical basis elements. The grading modes commute. This split is easy to recognize without guessing a global partition. Each matter basis vector belongs to $[\mathfrak g,\mathfrak g]$ by its nonzero weight, and every bracket lies in the matter span. Thus the indices occurring in bracket outputs must be exactly the matter indices. Mark those and test the conditions directly.

Every matter mode is within distance two of a grading mode. Hence a consecutive run of matter modes has length at most four, since its middle site in any subrun of length five would have no such neighbor. Moreover any nonzero bracket of two matter modes has output of joint weight the sum of their weights, by Jacobi with a grading mode. Neither input can occur in that output since the other weight is nonzero. All three indices are therefore distinct matter indices in a window of length three, so they belong to a single run. The matter algebra splits into commuting ideals of size at most four.

In the cochains of $\mathfrak n$ label a dual monomial by the sum of its underlying matter weights, so the induced action has the negative of that sum. The differential preserves labels. The twist vanishes on all matter modes. On each label $w$ the full complex is the tensor product of that matter complex with the exterior algebra on $\mathfrak a^*$ carrying differential $(\alpha-w)\wedge$. This follows by expanding the diagonal brackets. The latter factor is contractible when $\alpha\ne w$, by contraction against a vector where $\alpha-w$ takes value one. For $w=\alpha$ it has zero differential and every grading degree is available.

For each run compute the finite list of pairs (degree, label) with nonzero ordinary cohomology by elimination on at most $2^4$ cochains. A tensor product over a field has cohomology the tensor product of the cohomologies, as is seen by splitting each finite complex into its cohomology and contractible pairs. Choose one pair per run with total label $\alpha$ and total degree between $r-\dim\mathfrak a$ and $r$. The same dynamic program works since each run's labels can involve only the grading modes within distance two of it. In fact local multiplicities and a final binomial factor compute the Betti numbers here.

In Wang's Eq. (32) the $h_j$ are grading modes and the $y_{j,s},z_{a,k}$ are matter modes of nonzero weight. If those brackets admit any placement in the specified width, the preceding algorithm applies. More concretely, any nonzero $[y_{j,s},y_{j+1,t}]$ component in $z_{a,k}$ occupies three consecutive matter sites. Both distinct grading modes $h_j,h_{j+1}$ are within distance two of that $z$ and outside the triple. Hence $z$ is the middle site, with the two grading modes at the two sites immediately outside the triple. This is a restriction on the displayed encoding, without a claim about alternative encodings. The chain with physical order $h_1,y_1,z,y_2,h_2$ and brackets $[y_1,y_2]=z$, $[h_j,y_j]=y_j$, $[h_j,z]=z$ illustrates a regime B instance whose stable ideal is nonabelian.

### 6. Exact bit cost and remaining gap

The coefficients in [1] can have binary exponents in dyadic denominators. Forming a common denominator over the entire input would not give a polynomial bit bound. Every local algebraic question above uses a fixed number of entries of the normal-ordered structure constants and $\alpha$. Each entry is a sum of polynomially many listed coefficients. Eigenvalue labels require only fixed-degree real polynomial tests, by representing complex numbers as pairs and ordering distinct roots lexicographically. Dimensions, invariance, restricted traces, bracket vanishing and the dynamic program's local comparisons use only bounded matrix sizes and a fixed number of these root labels. Equivalently each such question is one of finitely many fixed real-closed-field formulas in the local entries. Eliminate quantifiers once for each template. This leaves a constant number of fixed-degree sign tests with rational coefficients on real and imaginary parts. Consistent local root ranks avoid the need to write any global algebraic-number field.

For clarity, after clearing fixed rational factors, a sign test expands into polynomially many terms of the form $(a+b\sqrt2)2^{-t}$ with polynomial-bit integers and binary exponents, since the degree is fixed. Sort by exponent and merge clusters whose successive gaps are at most $4L+10$, where $L$ bounds both the bit length of coefficients and the logarithm base two of the term count, increased to at least two. Each cluster has polynomial span. After factoring out the dyadic power of the last exponent in a cluster the sum is $A+B\sqrt2$ with integer coefficients of polynomial bit length. Its sign is exact by squaring if necessary. To see dominance at a large gap, one must account for possible irrational cancellation across a long cluster. Instead, separate the complete expression as $u+v\sqrt2$ with sparse rational dyadics. Decide signs of $u,v$ separately and, if needed, of $u^2-2v^2$, which again has polynomially many dyadic terms. **Only for each of these rational sums** apply the cluster procedure with $L$ chosen anew. The first nonzero cluster has magnitude at least the dyadic power at its last exponent, while every later term together has smaller magnitude by the gap and the coefficient and count bounds. This proves the claimed exact polynomial cost, in the spirit of [1, Appendix F.4.2].

The test in A permits arbitrary nilpotent quotients and does not require a diagonal action on the physical basis. The second algorithm treats some nonabelian stable ideals. Neither handles a general nonabelian stable ideal without the grading structure. Hardness in the remaining regime is unresolved.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091638/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998)

[1] Wang, [The Fermionic Cohomology Problem Is QMA₁-Complete on a Line, v2](https://arxiv.org/abs/2612.00956v2), especially Section 8.2, equations (31)–(32), Section 10 and Appendix F.4.2. [Problem #15998](https://github.com/OpenRSI-Foundation/physics-commons/issues/15998).

[2] Dixmier, [Cohomologie des algèbres de Lie nilpotentes](http://acta.bibl.u-szeged.hu/13787/), Acta Sci. Math. (Szeged) 16 (1955), 246–250, cited in [1] for the nilpotent case. Cagliero and Tirao, [Total cohomology of solvable Lie algebras and linear deformations](https://arxiv.org/abs/1403.4083), for context.

[3] [Lie algebra notes](https://www.maths.tcd.ie/~mozgovoy/data/notes_LieAlg_2019.pdf), Cartan solvability criterion and Lie’s triangularization theorem. For a different cohomology model see Aldi, Gharibian and Rudolph, [Lie Algebra Cohomology and the Quantum Satisfiability Problem](https://arxiv.org/abs/2612.20269).
