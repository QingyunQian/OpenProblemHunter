# A uniform neighborhood of every 2 + 6 decomposition

**Theorem.** There is a constant $\epsilon>0$ such that for $A\in U(2)$, $B\in U(6)$ and any $U\in U(8)$ within operator norm $\epsilon$ of $A\oplus B$, there are a block-preserving row permutation $P$ and row phases $D$ for which $DPU$ has antipodal spectrum. This includes perturbations coupling the two blocks. The radius obtained by compactness is existential. Monomial changes on both sides transport the statement with arbitrary row permutations.

For a unitary $W$ write $e_j(W)$ for the coefficient given by the sum of its principal $j$-minors. In dimension eight, vanishing of $e_1,e_3$ suffices by $e_{8-j}=\det(W)\overline{e_j}$.

The problem for an exact block diagonal center follows from two- and six-dimensional solvability. Stability is subtler. We need a sign-changing zero for the six-block on the regular part of a trace level, including when all principal three-minors in a good diagonal ordering vanish.

## 1. A row order with a nonzero third polynomial

Set $M=\max |B_{ij}|$. The matrix of squared moduli is doubly stochastic and hence a convex combination of permutation matrices. Each transversal used in this combination has positive entries in modulus. The expected sum of the moduli is $\sum_{ij}|B_{ij}|^3$. The row containing a maximal entry contributes at least $M^3$. The five other rows contribute at least $5/\sqrt6>2$. Thus there is a positive transversal with sum $S>3M$, using $M^3+2-3M=(M-1)^2(M+2)$. This choice uses [Ma's six-dimensional transversal estimate](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex).

Put it on the diagonal. Let $i,j$ index its two smallest entries in modulus, and $K$ the four other indices. The four lengths on $K$ have sum at least $2S/3>2M$. Keep the order if some principal triple minor is nonzero. Otherwise swap rows $i,j$.

**Claim.** In the latter case, at least one principal triple minor is nonzero after the swap.

Suppose all vanish in both orders. Pick any two-subset $T$ of $K$. Every minor with rows $T\cup\{s\}$ and columns $T\cup\{t\}$ for $s,t\in\{i,j\}$ vanishes. Hence the principal block on $T\cup\{i,j\}$ is singular. For an invertible $T$-block these minors say its whole Schur complement vanishes. For a singular $T$-block, pivot on a nonzero diagonal entry of $T$. The remaining three-square Schur complement, with the other element of $T$ first, has the form
$$
\begin{pmatrix}0&v^T\\w&H\end{pmatrix}.
$$
The four minor conditions say $wv^T=0$, so the first row or column vanishes. This proves singularity in both cases.

By complementary minors of the original unitary, every two-minor on the complementary pair $K\setminus T$ is zero. All principal triples there were also zero. Divide each of the four rows of the principal $K$-block by its diagonal entry. The resulting matrix $G$ has diagonal one, $G_{uv}G_{vu}=1$ and $G_{uv}G_{vw}G_{wu}=1$ for distinct $u,v,w$. The last identity follows since the triple determinant is $t+t^{-1}-2$ for $t=G_{uv}G_{vw}G_{wu}$. Hence $G$ has rank one. A four-square block of a six-square unitary has rank at least two since deleting two rows and two columns costs at most four in rank. This contradiction proves the claim.

Write $V$ for the selected and diagonally dephased six-block, with a fixed phase on any zero entry. Its lengths in increasing order are $a\le b\le c\le d\le e\le f$. They satisfy
$$
 2(a+f)< a+b+c+d+e+f.
$$
Indeed the four untouched entries sum to more than $2M$, and each of the two possibly changed entries is at least $a$. At least four entries are positive. The multiaffine polynomial $F(z)=e_3(\operatorname{diag}(z)V)$ is nonzero. Whenever the swap was needed, every nonzero monomial of $F$ contains exactly one of the two swapped indices because the determinants on triples containing both indices or neither were unchanged up to sign. In particular, if both new diagonal entries vanish, each monomial contains exactly one inactive phase.

## 2. A regular loop with odd determinant winding and a nonzero value

We seek a real analytic phase loop with zero trace, odd determinant winding, and $F$ nonzero somewhere. Regular means the phased nonzero diagonal terms are not all collinear. We record the justification for passing from a nonzero polynomial to an actual nonzero value on the closed polygons.

**Five or six positive lengths.** For $m\in\{5,6\}$ positive lengths, no nonzero homogeneous multiaffine polynomial $H$ of degree two or three on the $m$ active variables vanishes throughout a relatively open regular subset of $\sum \ell_i z_i=0$. To see this, gauge one phase to one, rescale so its length becomes one, and select two of the other terms that are noncollinear. Homogeneity and the common rotation permit this gauge. There are $m-3$ free variables and two unknown phases $x,y$ with positive lengths $u,v$. Set $S=1+\sum \ell_i z_i$, $T=1+\sum \ell_i/z_i$ on the free variables, using the rescaled lengths. Eliminating $y$ gives
$$
 R=\left(\prod z_i\right)\left[uTx^2+(ST+u^2-v^2)x+uS\right]=0 .
$$
The irreducibility calculation in [the odd-block proof, §3](oddblocks.md) applies word for word to either two or three free variables. Indeed, when one free variable is singled out the remaining product $S_0T_0$ is nonconstant. The two discriminant factors $ST-(u\pm v)^2$ have disjoint simple roots in the singled-out variable after clearing its denominator. The leading and constant coefficients of $R$ are coprime by setting one free variable to zero and imposing $S=0$ on the others with all remaining variables nonzero. Thus $R$ is irreducible of degree $m-1>3$. The eliminated polynomial, of degree at most three, would vanish identically by the same Bézout argument. Before eliminating $y$, the affine trace equation would divide the gauged polynomial. Multiaffinity makes the quotient constant. There is no constant term in the gauged polynomial, which rules this out. Gauging does not identify two distinct monomials of the same degree.

If all six lengths are positive and $a<f$, fix the phase of $f$ to one. For real $t$ use phases
$$
 (e^{it},\,s,\,w,\,we^{i\delta},\,se^{i\eta},\,1)
$$
and choose $s,w$ so the two middle arms sum to $-f-ae^{it}$. At zero offsets the arm lengths $b+e,c+d$ have sum greater than $f+a$ and absolute difference $|(e-d)-(c-b)|\le f-a$. In case of equality shorten the longer arm by a small internal angle. Thus an open set of offsets yields strict triangle inequalities for every $t$. The cosine rule with one fixed orientation gives analytic periodic solutions. The determinant has odd winding by the single phase $e^{it}$ and the two squares $s^2,w^2$. The variables $t,\delta,\eta$ sweep an open patch in the gauged regular trace level, since the two arms are noncollinear. The nonvanishing statement selects offsets giving $F\ne0$ somewhere.

If all six lengths coincide, use two equilateral triples with one rotating once and the other fixed. All configurations on this loop are regular and the determinant has winding three. Allow small constant phase offsets on four of the six entries and adjust two noncollinear entries of the fixed triple to restore zero trace. The adjustment exists periodically and analytically by the local inverse for the sum of those two entries, since the perturbed target stays uniformly near the old sum. At a fixed $t$ the four offsets parametrize a regular open patch. Winding stays odd by homotopy, and we may again choose a nonzero value of $F$.

With five active entries, the strict polygon inequality ensures regular trace closures. For example a strictly nondegenerate cyclic polygon exists for any positive lengths satisfying that inequality, or one can assemble a nondegenerate triangle from one side and two groups with variable resultant lengths. Write $F=z_{\mathrm{inactive}}H_2+H_3$. By the preceding nonvanishing argument some regular configuration makes at least one coefficient nonzero. Rotate the inactive phase around the circle.

**Four positive lengths.** There are two inactive indices, and $F=z_iH_2+z_jH'_2$ by §1. Take a nonzero coefficient polynomial on the four active entries. We show it cannot vanish on every regular closure. Unless the four lengths are equal, fix a phase to one and select a free variable $z$ of a different length, leaving $x,y$ as the unknown pair. The strict polygon inequality supplies an open arc of $z$ on which both distinct orientations exist with $x,y$ noncollinear. After scaling as above, $S=1+\ell z$, $T=1+\ell/z$, with $\ell\ne1$. The displayed polynomial $R$ now has total degree three and leading and constant coefficients $u(z+\ell)$ and $uz(1+\ell z)$, coprime. If the eliminated quadratic vanished on both orientations, division in $\mathbb C(z)[x]$ would give zero remainder because the two roots are distinct throughout an arc. Primitivity gives divisibility by $R$ in $\mathbb C[z,x]$, impossible by degree unless the eliminated polynomial is zero. The affine trace factor again rules this out. For four equal lengths take two opposite pairs with independently variable phases. The coefficient of the square of the first phase is the negative coefficient of that pair in the original quadratic. Every pair can be first, so a nonzero quadratic has a nonzero regular value. Now fix the other inactive phase and rotate one inactive phase with nonzero coefficient. This gives the required loop in every case.

## 3. The transverse two-dimensional perturbation

Let $Y(t)$ be the resulting phased six-block. With a continuous square root $q(t)$ of $\det Y(t)$ along the lifted real line, $e_3(Y(t))/q(t)$ is real by unitarity and changes sign after a full turn. It is analytic and nonzero somewhere. Choose an isolated sign-changing zero $t_0$.

Choose a row order of $A$ with nonzero diagonal and dephase its two diagonal entries to the same positive length $h$. The determinant is then one by the two-dimensional complementary-coefficient identity. Use phases $e^{i(\theta+\phi)},e^{i(\theta-\phi)}$ where $2h\cos\phi=s$ for $s$ near zero. The resulting block $X$ has trace $se^{i\theta}$ and determinant $e^{2i\theta}$. Adjust two noncollinear active phases of $Y(t)$ near $t_0$ to give $\operatorname{tr}Y(s,t)=-se^{i\theta}$. This is possible analytically by regularity. Lift the square root continuously on a small rectangle. Then
$$
 \frac{e_3(X\oplus Y)}{q}
 =\frac{e_3(Y)}q+s\frac{e^{i\theta}e_2(Y)-e^{3i\theta}}q .
$$
The first term is real throughout. Choose $\theta$ so the imaginary part of the second coefficient at $(0,t_0)$ is nonzero. This is possible since the real trigonometric polynomial has a nonzero third harmonic, while the term involving $e_2$ has only first harmonics. Choose two $t$-faces giving opposite real signs at $s=0$, close enough to keep the imaginary coefficient of constant nonzero sign. Choose two sufficiently small opposite $s$-faces to preserve the real signs throughout the $t$-faces. The imaginary signs are opposite on the two $s$-faces.

For an arbitrary full unitary close to $A\oplus B$, keep the same row order and phase conventions, adjusting the same two noncollinear phases to preserve total trace zero. The implicit function theorem with the matrix entries and $(s,t)$ as parameters gives this on a sufficiently small rectangle. We never divide by a diagonal entry that was zero at the center. Use the unperturbed $q(s,t)$ to divide the full third coefficient. All strict boundary signs persist by compactness. The two-dimensional intermediate value theorem gives a common zero, since a boundary map with these signs is homotopic away from zero to a nonsingular affine boundary map of winding $\pm1$. Thus both odd coefficients vanish. Compactness of all block centers gives a uniform positive radius, as in [the 3 + 5 proof](oddblocks.md).

This result supplies no numerical radius for the whole family and no coverage assertion for arbitrary $U(8)$.
