# Worldsheet index congruences sufficient for global anomaly cancellation

## What data enter the test

Here is **one sufficient condition**, which can be stronger than necessary. It makes sense for a closed string or an orientifold. It does not demand that the physical bordism group vanish. There is a topological constant for each choice of dimension and allowed background structure, just as a charge quantization condition can depend on the global form of the group. Once those constants have been fixed, the test is on the string data. No value of an eta invariant on a spacetime generator enters it.

Use the usual anomaly matching hypothesis in the following precise form. The perturbative theory has a complete integral list of anomaly sources from its worldsheet spectrum and couplings. These are chiral kinetic operators, including reality type, ghosts, self-dual fields with their lattices, and quantized classical inflow terms, including the prescribed quadratic refinements. Include any further invertible terms specified in defining the vacuum. Massive pairs with an invariant, globally defined mass regulator can be discarded in pairs. The hypothesis is that these data compute the anomaly by the ordinary determinant, Pfaffian, self-dual and inflow rules. It makes no assumption about cancellation. If an independent flat sector is allowed but unspecified, a test using only ordinary perturbative traces cannot certify it.

Let $B$ denote the full background structure, including the actual global gauge group, tangential structure, higher fluxes and specified trivializations in Green–Schwarz Bianchi identities. Use the following rules to make an integral list $D$.

* Take signed massless BRST multiplicities with spacetime chirality, spin and representation labels, resolved before taking an unrefined numerical trace. Pair a sector with its conjugate according to its reality condition. Use primitive real or quaternionic operators where appropriate. In particular a single Pfaffian is not half of an entry to be rounded after reduction modulo two.
* In an orientifold the closed projector is the parity average on the already internally projected closed space. The uninserted and inserted traces are the torus and Klein bottle contributions in direct-channel normalization. In the open sector use the same average of the annulus and Möbius traces on the whole oriented open space with brane images and Chan–Paton actions included. For labels interchanged by parity take the trace on their orbit. For invariant labels retain the crosscap sign. For example, exchange on $n\otimes n$ gives $(n^2\pm n)/2$ before taking any congruence. Keep the projected representation if the stack acts as a gauge group. For larger projections take the actual invariant subspace, including all twisted sectors.
* Require the consistency and tadpole conditions of the vacuum, including any torsion charge conditions. Read the quantized source for inflow from the closed couplings, disks and crosscaps. Thus for additive sources use $x=x_{\rm closed}+x_{\rm crosscap}+\sum n_i x_i$, with the physical signs, images and charge lattice. Keep the integral or generalized-cohomology operation on this source, including torsion, not only the Chern character. If the normalized quadratic operation obeys $Q(x+y)=Q(x)+Q(y)+b(x,y)$ with bilinear $b$, expand it in the integral list using
$$
 Q\Big(\sum_i n_i x_i\Big)=
 \sum_i n_i Q(x_i)+\sum_i {n_i\choose 2}b(x_i,x_i)
 +\sum_{i<j}n_i n_j b(x_i,x_j).
$$
Here phases are written additively in $\mathbb R/\mathbb Z$. Keep any separate constant $Q(0)$ after normalizing. Include fixed sources with multiplicity one. This identity follows by repeated addition and subtraction and does not divide a torsion pairing by two. If the operation or lattice has no such splitting, keep the whole quantized system as one entry.

An entry names an operator or a quantized action as a natural construction on background fields, never its unknown global phase. Use formal integral sums, with negative multiplicity meaning the inverse theory. Permitted identities are direct sum, globally regulated pair cancellation, isomorphism of the defining bundles with their structures, and exact identities of quantized actions such as the one above. In particular equality of local anomaly polynomials alone is **not** an identity of entries.

## The sufficient condition

Choose finitely many background constructions $f_i:B\to B_i$ sending every allowed background and bordism functorially to another one. Identity maps are allowed. Examples include extending a principal bundle along a homomorphism and forgetting extra data unused by an operator. For each choose a positive integer $e_i$ that annihilates
$$
 (f_i)_*\Omega_{d+1}^{B}\ \subseteq\ \Omega_{d+1}^{B_i}.
$$
It suffices to kill the whole target group. For a zero image take 1. An unavailable annihilator simply disallows that choice. These are constants independent of the spectrum. Differential data must have the usual bordism extension property once their underlying topological data extend, or one must use the corresponding refined bordism group.

Require the integral identity
$$
                D=\sum_i e_i f_i^* D_i ,                  \tag{1}
$$
where $D_i$ are virtual lists of well-defined primitive operators and quantized actions on $B_i$, **each with zero total local anomaly** on its own structure, with local trivializations included. They need not be spectra of other string vacua. This last feature makes (1) usable with virtual representations. All equalities in (1) are at the level just described. A Green–Schwarz coupling cannot be divided unless the resulting entry is independently quantized. One cannot discard a trivialization on which a term depends.

For a fixed finite free list of labels one obtains a practical version. Compute the integral kernel of the local polynomial matrix on each target, imposing any further quantization restrictions first. With chosen legal kernel generators as columns, pull the columns back by character restriction and the corresponding operations on the couplings, multiply them by $e_i$, and test integer column membership of $D$. Smith normal form gives equality and divisibility conditions. Using a sublattice of legal generators still gives a sufficient test. With one identity map and a finite bordism group of exponent $e$ the simplest rule is divisibility of every signed primitive coefficient by $e$, with the divided local identity checked. This can be used even when the relevant group has many generators.

## Why this proves the global statement

For a list $D_i$ with its local anomaly canceled, the Dai–Freed and inflow gluing laws give a character $\chi_i$ of $\Omega_{d+1}^{B_i}$. Specifically, disjoint union multiplies the phases and orientation reversal inverts them. On a boundary the index formula and the quantized inflow boundary law reduce the combined phase to the exponential of the integrated total local anomaly, equal to one. This step uses a globally defined inflow prescription, including any Wu or quadratic refinement data. It is why a formal factorization in real cohomology would not suffice.

The operators and quantized actions on the right side of (1) evaluate on $Y$ as those of $D_i$ on $f_iY$. Thus for **each** closed allowed background $Y$,
$$
 \mathcal A_D(Y)=\prod_i \chi_i((f_i)_*[Y])^{e_i}
                =\prod_i \chi_i(e_i(f_i)_*[Y])=1 .
$$
This also covers backgrounds which are not mapping tori. The separate local checks are essential since otherwise a factor need not descend to bordism.

For example, for independent spin structure and finite gauge group $G$ in four dimensions, without further background fields used by the entries, $|G|^4$ suffices for the identity construction. The spin bordism spectral sequence in total degree five has possible terms in bidegrees $(5,0),(4,1),(3,2),(1,4)$. Each is killed by $|G|$ by transfer to the trivial subgroup in positive homological degree. Four successive quotients give the stated conservative bound even with extensions. No group-specific eta computation is necessary.

There is also a useful family consequence. With a common background type and fixed source labels, spectator multiplicities with quadratic dependence as above give a vector polynomial in $n_i$, $n_i n_j$, $\binom{n_i}{2}$ and 1. Modulo $e$ this list has a simultaneous period $e$ for odd $e$ and $2e$ for even $e$, by $\binom{n+L}{2}-\binom n2=Ln+\binom L2$. Thus the divisibility part of the identity test propagates to all those residue classes. The exact local and tadpole tests must still be done. This claim does not treat a change of gauge rank as changing a spectator multiplicity.

## An explicit chiral test with a crosscap projection

The following specialization avoids even large multiplicity divisibility. In $d=4$ take spin backgrounds with a direct product of $SU(n)$ factors, $n\ge2$. Use ordinary complex Weyl representation entries, with right minus left or the opposite convention consistently. Suppose the remaining sources vanish by the integral identities above or pass a separate instance of (1). In particular this specialization does not drop a nonzero RR term. For each $SU(2)$ factor require
$$
 \sum_{\lambda} N_\lambda
 \binom{l_\lambda+2}{3}
 \prod_{j\ne i}\dim R_{\lambda j}=0\pmod 2 ,                \tag{2}
$$
where $l$ is the nonnegative highest weight and $N$ is the signed *projected* index. Require vanishing of each ordinary cubic gauge anomaly on the other factors. These are purely character tests. A spectator symmetric projection on $n$ copies of a doublet contributes $n(n+1)/2$, even for $n=0,3\bmod4$, while an antisymmetric one contributes $n(n-1)/2$, even for $n=0,1\bmod4$. Dropping the Möbius sign loses this distinction.

To prove sufficiency, extend every $SU(2)$ to $SU(3)$ by $3\mapsto2+1$. Lift $V_l$ virtually by
$$
 \operatorname{Sym}^l3-\operatorname{Sym}^{l-1}3
$$
with negative powers zero. Restriction telescopes to $V_l$. The cubic coefficient of this lift is $\binom{l+2}{3}$ modulo two. Indeed evaluate the cubic on $\operatorname{diag}(1,1,-2)$ and divide by $-6$. For $\operatorname{Sym}^l3$ the trace is $\sum_{k=0}^l(l-k+1)(l-3k)^3$. Summing or taking generating functions gives the normalized series $t(1+t)/(1-t)^6$. Multiplication by $1-t$ takes the difference, giving $t(1+t)/(1-t)^5$, congruent modulo two to $t/(1-t)^4$. Dimensions on all spectator factors are unchanged by the lift. By (2) the resulting cubic on each new factor is even. Subtract half that integer times $3-\bar3$ on this factor alone. This kills its cubic, restricts to zero and affects no other cubic. There are no mixed linear traces for these groups. Thus the virtual extension has zero local anomaly.

The target spin bordism group in degree five is zero. In the spin spectral sequence for the product of $BSU(n)$ with $n\ge3$, the only possible term is $H_4(-;\mathbb Z/2)$ in bidegree $(4,1)$. The incoming differential from integral degree six is dual to $\mathrm{Sq}^2$ after mod-two reduction, and $\mathrm{Sq}^2 c_2=c_3$ on each factor. Hence it is onto. This is (1) with $e=1$. In particular a chiral spectrum need not be vectorlike to pass.

The general condition is sufficient, not claimed necessary. It supplements ordinary sewing. It gives no automatic guarantee for a vacuum whose global gauge form, torsion RR data, or anomaly matching inputs are unknown.
