# A fixed list of tests and a cluster-limit example

Use the massive complete field-net class of [the argument](proof.md), in its minimal form with global cyclicity, isotony, covariance and graded locality. There is no additivity, wedge or point-field assumption. The spectrum and isolated shells are those of the given free asymptotic representation. Assume a unitary $S$ preserving grading, commuting with this representation, and acting identically on vacuum and one-particle space. Failure of these side conditions rejects the input.

**Theorem.** In this class a realization with $W_{\rm out}^*W_{\rm in}=S$ exists if and only if there exists one choice of the data below such that for each finite selection of tests below there exists a finite Hermitian matrix satisfying them. Include all indices occurring in the selection and its positive-semidefinite constraint. In the single massive scalar case in $2+1$ dimensions include the final transverse tests as well. The outer choices are simultaneous and do not depend on the finite selection. This is a characterization by a family of feasibility problems over known constants, with no claim of computable selection or exact decidability over arbitrary real input.

## Indices and data

* Fix a graded orthonormal basis $e_i$ of asymptotic Fock space with $e_0=\Omega$, and $P_l$ the projection through index $l$. Fix a countable dense subgroup of the covering proper orthochronous Poincaré group containing rational translations and the central spin generator when applicable. Use the given representation $U_0$ including the ordinary spin-statistics relation. Fix countably many letter slots of both parities in bounded double cones (rational cones suffice, with repetitions), their formal adjoints, and all subgroup translates with the actual transformed cones. Translation of labels here means group action, extended to words by acting on every letter, commuting with formal adjunction and respecting the group law. Slots can represent zero. A $2\pi$ rotation acts on a homogeneous letter by its grading sign, imposed by the central relation below. A word can be empty, denoted by $1$.
* Fix countably many ordered lists $L$ of normalized one-particle packets with definite mass and grading. Within each list choose open velocity patches with disjoint compact closures in the open unit ball, with packet supports compactly inside their patches. Use smooth compact momentum packets from dense families. Include singletons, and take lists whose graded free products span a dense subspace together with $\Omega$ (momentum-cell partitions away from coincident velocities suffice). In the scalar case include a particular two-packet list with closures separated along coordinate one. Denote free products, in creation operator normalization, by $\Phi(L)$.
* For every word-index pair $x=(w,i)$ and positive integer $r$ choose a finite complex rational vector $a_{xr}$ in the given basis. For every $i,r$ choose a finite rational complex sum $b_{ir}$ of symbols $(w,0)$.
* For each list, entry and $r$ choose a finite sum of homogeneous filtered letters of its parity with rational complex coefficients. An individual term is
$$
 B_t=\int f_t(x)g(z)\,\alpha_{(t,x)+z}(a)\,d^s x\,d^{1+s}z .
$$
Here $\alpha$ denotes translation of a letter, $\widehat f_t(p)=\widehat f(p)e^{-it\omega_m(p)}$, $\omega_m(p)=\sqrt{|p|^2+m^2}$, with inverse spatial transform using $e^{ipx}$ and $U_0(t,x)=e^{iHt-iP x}$. The spatial momentum cutoff $\widehat f$ is smooth compact within the assigned velocity patch. The multiplier $\int g(z)e^{iEz^0-ip z^{\rm sp}}dz$ is smooth compact and supported in an isolation neighborhood meeting the vacuum translation spectrum only on that positive shell. Use fixed countable smooth dense families in such open supports, with the usual test-function topology on compact exhaustions. Filtering need not project onto a particular species among equal masses. Approximation tests choose the desired vector. For each list of length $m\ge2$ and $r$ choose a positive integer $T_{Lr}$.
* Define requests $(Q,Y,\epsilon)$ as follows. For each entry at each accuracy, request the single chosen sum at time zero on $\Omega$, with target its packet and $\epsilon=2^{-r}$. For each list of length $m\ge2$, $r$, integer $t\ge T_{Lr}$ and both signs, request the ordered product of these sums at common time $-t$ or $+t$ on $\Omega$, with target $\Phi(L)$ or $S^*\Phi(L)$ respectively, and $\epsilon=2^{m+1}(m+1)\sqrt{m!}\,2^{-r}$. Additional scalar requests below use the same rule for quadrature. For every request $q$ and every integer $j\ge1$ choose an integer $N_{qj}\ge1$.
* For a request and $l\ge1$, form $Q_l$ by expanding each term of the product as a scalar-weighted integral of ordered words on $\Omega$. In the full integration space of each term take the box $[-l,l]^D$ and cube mesh $2^{-l}$. At each cube's rational center take the word of translated letters, weighted by the **integral of the scalar weight** over the cube including all coefficients. Times are integers, so the translations used are in the subgroup. This specifies a finite sum of $(w,0)$ independently of the matrix. All targets, coefficients, finite projections and tail norms are constants determined by input and data. Precision for approximating constants on a computer is a separate issue.

## Tests

Use the conjugate-linear first-slot convention. Write $E_i=(1,i)$, $a x=(aw,i)$ for $x=(w,i)$, and identify a finite basis vector with its sum of $E_i$. Use $[x,y]=G_{xy}$ extended sesquilinearly to finite sums, and $D(x)=[x,x]$. Equalities are real and imaginary equalities. A bound on complex modulus may equivalently be a two-by-two positive-semidefinite test.

1. For every finite list of indices $x_h$ require $([x_h,x_k])\succeq0$, $D(x_h)\le1$ and $[E_i,E_j]=\delta_{ij}$ for every $i,j$.
2. For each letter $a$, all $x,y$ and all finite lists impose
$$
 [a x,y]=[x,a^\dagger y],\qquad
 ([x_h,x_k]-[a x_h,a x_k])\succeq0 .
$$
Put $[x,y]=0$ for unequal total parities $|w|+|e_i|$ modulo two. For all words $u,v$, all $i,y$ and all letters $a,b$ with strictly spacelike separated closed cones require
$$
 [(uabv,i),y]=(-1)^{|a||b|}[(ubav,i),y].
$$
For the central spin rotation $z$ require $[(u(z a)v,i),y]=(-1)^{|a|}[(uav,i),y]$ whenever this relation applies.
3. For every $x,i,r$ require
$$D(x-a_{xr})\le 2^{-2r},\qquad D(E_i-b_{ir})\le 2^{-2r}.$$
4. For each subgroup element $g$, word $w$, indices $i,j$ and $l\ge1$, let $h_i=U_0(g)^{-1}e_i$, $h_j=U_0(g)^{-1}e_j$. Impose
$$
 \left|[E_i,(g w,j)]-\sum_{a,b=0}^l
 \overline{(h_i)_a}(h_j)_b [E_a,(w,b)]\right|
 \le\|(1-P_l)h_i\|+\|(1-P_l)h_j\| .
$$
Here $g w$ acts on letters, and the contraction bound controls both omitted tails.
5. For every request $q$, $j\ge1$ and **every** $l\ge N_{qj}$ impose
$$
 D(Q_l-P_lY)\le(\epsilon+2^{-j}+\|(1-P_l)Y\|)^2 .
$$
This includes every integer time specified above. Fixed-time strong convergence follows by dominated convergence of the bounded translated word at cube centers against the integrable scalar weight, setting the approximant to zero outside the expanding box. The order of limits is $l\to\infty$, then $j\to\infty$, then $t\to\infty$ at fixed $r$, then $r\to\infty$.
6. **Additional scalar case.** For one massive scalar in $2+1$ dimensions use the two entries of the designated list at **fixed** accuracy $r=2$. For each $h\ge1$ choose two known smooth compact momentum packets $u_h,v_h$ from fixed countable dense families in the respective velocity patches, of norms between $1/2$ and $2$. Add single requests for those very same two fixed sums at time zero with targets $u_h,v_h$ and tolerance $2^{-h}$. Choose one positive integer $C$. For each positive integer $b,h$ form $F_{bh}=\Phi(u_h,U_0(0,b e_2^{\rm sp})v_h)$ with unit spatial direction $e_2^{\rm sp}$, and require the scalar inequality
$$
 \|P_h(I-S^*)P_h F_{bh}\|
 \le C(1+b)^{-3}+20\cdot 2^{-h}+2\|(1-P_h)F_{bh}\|.
$$
The left side uses only the indicated finite block. The tail on the right uses the known product norm and the first coordinates. These necessary tests can reject all branches in the example below without reconstructing local operators.

## Why the list suffices

For necessity use the given net in incoming coordinates. Choose countably many contractions for cyclicity and shell interpolation, allowing finite products supported in a common larger cone as single letters. Dense spectra of vectors on each isolated shell here mean density after projecting the cyclic family onto the shell. Smooth filtering and cutoffs with room around each patch give the required approximations, with arbitrary slack by making the initial errors smaller. Choose the times by massive Haag–Ruelle convergence and telescoping free products, and the quadrature thresholds by fixed-time convergence. For test 6, the two actual single vectors $u,v$ at accuracy two have norms between $3/4$ and $5/4$ and compact support in the patches. Choose the extra approximants to them. The equal-time commutator estimate in [the argument](proof.md) applies to each of the finitely many terms. Integration from $-\infty$ to $+\infty$ yields
$$\|(I-S^*)\Phi(u,U_0(0,b e_2^{\rm sp})v)\|\le C(1+b)^{-3}$$
with a single finite $C$ (take at least five powers in the integrand and enlarge the constant at bounded $b$). Replacing $u,v$ by the approximants costs at most $2\sqrt2(2+2)2^{-h}$ by unitarity and the two-boson norm bound. Truncating the input costs at most twice its tail. Thus the extra tests hold.

For sufficiency use compactness of the product of closed unit disks on the entries. Every listed test is closed and finite in those entries, so a common kernel exists. Completion after quotient by null vectors gives exactly the prescribed Hilbert space by the first half of test 3. Test 2 defines homogeneous contractions by left multiplication with the required adjoints. Test 4 at arbitrarily large cutoff implements the subgroup action, and the second half of test 3 gives global cyclicity. Taking all real translates whose closed cones fit inside each open region gives a covariant net by strong continuity and strong closure. Spacelike swaps persist by approximation from strictly separated cones. Test 5 and its ordered limits give the prescribed asymptotic maps on a dense set by the massive scattering theorem, as detailed in [the argument](proof.md). Test 6 for the reconstructed kernel also forces $u_h\to u$, $v_h\to v$ by the extra requests, recovering the displayed rapid estimate at fixed $b$ as $h\to\infty$. It adds no physical assumption. There is no uniform finite depth at which all choices of the outer data have to fail.

## Exclusion despite norm convergence under cluster separation

Take this scalar input and temporarily label $n$ particles. At fixed total pair momentum above threshold the two-body relative direction in the pair rest frame ranges over a circle with invariant angular measure. On this fiber take $K=(1-\partial_\theta^2)^{-1}$ with eigenvalues $1/(1+\ell^2)$ for $\ell\in\mathbb Z$. Ignore the null threshold set. Define
$$
 S_n=\exp\left(i\sum_{i<j}K_{ij}\right)
$$
and restrict to bosons, with empty sums zero. Each term acts on its own pair and as identity on spectators. Different choices of rest-frame boosts induce rotations, under which $K$ is invariant, including the half-turn for interchange. Thus the sum preserves permutation symmetry and commutes with the Poincaré representation. The direct sum is unitary and has the required vacuum and one-particle action.

For fixed particle numbers, separate any two groups by a common large spatial translation of one group. Conjugate the exponent by that translation. Internal terms are unchanged. Each cross term tends strongly to zero. Indeed on almost every pair fiber the translation of just one member acts, up to a constant, by multiplication by $\exp(i b A\cos(\theta-\theta_0))$, with $A>0$ because the rest-frame spatial projection of a spacelike direction is nonzero and relative momentum is positive. This multiplier tends weakly to zero by oscillation (approximate the integrable angular density away from the two stationary points and integrate by parts). The compact angular operator then sends it on each fixed fiber vector to zero in norm. Integrate by domination and undo the phase. Uniform boundedness at fixed $n$ gives strong convergence of the exponential by polynomial approximation, to the product of internal scattering operators. Symmetrize the translated product afterwards. This proves the ordinary separated-cluster **norm limit** for finite-particle products. No claim is made about stronger cluster hypotheses imposing a rate or smoothness of connected amplitudes.

Yet test 6 cannot hold along any common feasible branch. The extra single requests and tests 1–5 would supply a nonzero pair $u,v$ and the displayed cubic decay. Put $F_b=\Phi(u,U_0(0,b e_2^{\rm sp})v)$, of fixed positive norm $d_0$ by disjoint supports. For some fixed $M$ and every integer $b\ge1$, at least $d_0/2$ of its norm lies in angular modes $|\ell|\le M(1+b)$. To see this approximate the two packets **once** by smooth compact functions in their separated patches with product error below $d_0/8$, uniformly in $b$ by unitarity of translation. For that approximant the norm of the angular derivative is bounded by $C'(1+b)$. The pair variables range over compact momenta away from threshold, and differentiating either translated term of the symmetrization costs at most one factor of $b$. The Fourier tail in norm is at most $C'/M$, proving the claim by increasing $M$ and returning to the original packets.

On these modes $|1-\exp(-i/(1+\ell^2))|\ge (2/\pi)/(1+M^2(1+b)^2)$. Hence the left side of the rapid estimate is at least $c(1+b)^{-2}$ with $c>0$. Choose $b$ large relative to the branch constants, then $h$ large at that fixed $b$. The scalar inequalities contradict this bound. Equivalently compactness forces a failed finite subsystem for every choice of data. The contradiction uses the rate enforced by the fixed interpolators in test 6, which is invisible to the unqualified cluster limit. It supplies an exclusion and does not turn the full inverse problem into an algorithm.
