# PC-10737 · All-order hybrid KLT kernels with arbitrary odd four-point coefficients and a finite linear test at each weight

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[All-multiplicity classification of local higher-derivative KLT double-copy kernels](https://openrsi.foundation/openrsi-physics/commons/p/PC-010737/)

**Partial result**

Every two-slope four-point family in equations (23)–(24) of arXiv:2302.04895 extends, with no restriction on any odd coefficient, to local factorizing minimal-rank identities at all multiplicities. I prove the hybrid decomposition for all identities with the prescribed two relation spaces and parameterize them by the exponential of a field-theory kernel deformation satisfying linear residue rules. At relative Mandelstam weight h these rules need only contact ansätze through h+3 legs and a last BCJ check at h+4 legs. Complementary-basis inverse kernels are polynomial order by order.

Formal tree EFT with generic Mandelstam kinematics and massless factorization. The construction specializes to generic lower-dimensional momenta where the selected bases remain invertible. It does not prove that minimal rank alone forces string monodromy at all multiplicities. Other relation spaces, cubic-free and nonminimal identities and global analytic resummation remain outside the result.

## Result and conventions

Use formal massless tree EFTs at generic kinematics, first without dimension-specific Gram relations. A local doubly ordered amplitude has only simple channel poles compatible with both cyclic orders, and a polynomial contact ambiguity at each derivative order. Cubic couplings are normalized to the standard biadjoint one. At weight $h$ above that theory the degree in Mandelstam variables at $n$ points is $h+3-n$. Residues use a coherent orientation convention on lower orderings. Signs from sewing can be absorbed into the cut maps below.

Let $F$ denote field-theory KK and BCJ relations and $G_a$ the usual open-string monodromy space of slope $a$ with $G_0=F$. Equivalently, in the complex phase insertion relation one moves a distinguished leg successively through a fixed linear order with phase $\exp(i\pi a\sum s_{1j})$ from the crossed legs. Impose both signs and all relabelings, with the odd equation divided by $a$ at zero slope. Here $s_{ij}=2p_i\cdot p_j$. The dimension of each relation space at generic momenta is $(n-3)!$. A pair of types gives the spaces for the two ordering indices. Transpose exchanges them.

The result for prescribed types $G_a,G_b$ is the parameterization

$$M=Z_a\star\exp_\star L\star Z_b^t.\tag{1}$$

Here $Z_a$ is the disk matrix of type $G_a,F$, $\star$ denotes contraction over an $F$ index with the field-theory momentum kernel, and $L$ is a positive-weight sequence of $F,F$ matrices. The rules for $L$ will be linear and finite at each weight. In particular the outer slopes are independent. The proof also establishes the unrestricted symmetric exponent in the proposed four-point formula. This is a formal-series result. Zeros of resummed functions at finite kinematic points are a distinct issue.

## Standard inputs and a sewing lemma

Write $m_a$ for the double-partial inverse string kernel, with $m_0$ the cubic BAS matrix. Use the standard complementary bases

$$\mathcal L=(1,\sigma,n-1,n),\qquad\mathcal R=(1,\rho,n,n-1),$$

where the middle entries permute $2,\ldots,n-2$. The inverse $S_a$ of $m_a[\mathcal L|\mathcal R]$ is the sine momentum kernel. Its entries are products of $n-3$ factors $\sin(\pi a X)/(\pi a)$, with $X$ linear combinations of Mandelstams and the usual ordering signs. In particular it is polynomial coefficient by coefficient. Use $X\circ_a Y=X[:,\mathcal R]S_aY[\mathcal L,:]$ for contraction of compatible indices. Thus $\star=\circ_0$. These formulas also apply when either external index is absent. At a fixed multiplicity the row and column order sets in a minor are kept distinct. A square matrix in the contraction has its inverse indexed by the column basis first, then the row basis. In these coordinates the contractions are ordinary matrix products of basis blocks, hence associative for compatible contractions and independent of the choice of invertible minor by the generalized inverse identity.

The only string inputs needed are the standard tree disk and inverse-sine identities. The disk amplitude $Z_a[P|Q]$ integrates a Parke–Taylor form of order $Q$ over the real disk cell $P$ with Koba–Nielsen powers $a s_{ij}$ and normalization tending to $m_0$. The cell contours obey $G_a$ by monodromy and the form ordering obeys $F$ by partial fractions and integration by parts. The inverse sine matrix $m_a$ has type $G_a,G_a$ by the cycle intersection formula. Both have leading term $m_0$ and ordinary massless tree factorization. In the disk formula the pinched interval contributes $a\int_0^1 x^{a s_I-1}dx=1/s_I$ when both orders support the cut, and leaves two lower disk integrals. Positive powers of the normal coordinate are regular at zero channel invariant. For cycle intersections a shared face gives the same unit residue through the elementary sine or tangent propagator and the product of the two lower intersections. Massive poles expand locally about the origin. These inputs are used for actual disk and intersection amplitudes only. No algebraic independence of their period constants is needed.

We give some details ensuring that gluing has no extra poles. At a generic point of a massless divisor $s_I=0$, fix the other invariants locally and write

$$m_a[\mathcal L|\mathcal R]=R/s_I+O(1),\qquad S_a=S^{[0]}+s_I S^{[1]}+\cdots.$$

If the divisor is supported in both complementary bases, then

$$R=E_L\,(m_{a,l}\otimes m_{a,r})\,E_R^t.\tag{2}$$

The middle factors are invertible lower basis blocks and the two rectangular maps have full column rank. To check the rank statement, choose the side of the split containing at most one of the three anchors $1,n-1,n$. A common channel either contains only permuted labels or contains 1 and some permuted labels. A set containing just anchor $n-1$ or just anchor $n$ and other unanchored labels cannot be consecutive in both bases, because that anchor is flanked by the other anchors in one of them. For a common channel the unanchored block can be ordered arbitrarily and inserted as a single label in the complementary ordering. For a block containing 1 its other entries follow 1, and after contraction the node replaces 1. In either case the allowed rows on each side contain independent lower bases in Cartesian product. This proves injectivity of the maps evaluating lower ordered data on the cut-compatible rows, with zeros on incompatible rows. Orientation signs and any ordering reductions are included in $E_L,E_R$. The same statement applies to residues with spectator ordering indices, with the spectator-dependent coefficients in place of one of the maps.

From the inverse relations and $m_a S_a m_a=m_a$ one has

$$S^{[0]}R=R S^{[0]}=0,\qquad R S^{[1]}R=R.$$

Consequently $E_R^t S^{[0]}=S^{[0]}E_L=0$ and

$$E_R^t S^{[1]}E_L=(m_{a,l}\otimes m_{a,r})^{-1}.\tag{3}$$

For a channel under study one can always first relabel anchors so 1 lies on the chosen side and the last two anchors on the other side. Thus (2)–(3) suffice to analyze every channel of a basis-independent contraction. If the residues of the contracted indices are in the corresponding lower relation spaces, the apparent double pole and both terms involving one regular part vanish. The single residue is the contraction of the two residues with the tensor product of the lower kernels. This proves local factorization for products of factorizing inputs. It also proves the same bilinear residue rule for inputs whose cuts are arbitrary sums of lower compatible tensors. Locality away from massless divisors is automatic from polynomial $S_a$ and locality of the factors. Incompatible spectator channels have zero residue. This is a useful form of cut compatibility because it does not assume the input sequences individually obey nonlinear self-factorization.

## Polynomial inverse and the identity property

Let $M$ be any factorizing local matrix of types $G_a,G_b$ with leading $m_0$. Its rank is minimal by the relation spaces and the invertible leading minor. The product $M[\mathcal L|\mathcal R] S_b$ is polynomial order by order. Indeed only simultaneous poles of the two bases occur in the block of $M$. At every such pole the residue rows lie in the row space of the residue of $m_b$ by the lower right relations and the preceding rank argument. They are killed by $S_b^{[0]}$. This proves the assertion in the fixed bases, without using any change of basis that could add denominators. Since the product starts with the identity, its formal inverse is polynomial at each order too. Thus

$$S_M=S_b\big(M[\mathcal L|\mathcal R] S_b\big)^{-1}$$

has no spurious poles in complementary bases. Other minors give the same compatible product wherever defined. Repeating (2)–(3) for $M$ with its own lower blocks proves physical factorization of that product. In particular the generalized relations are precisely the two prescribed spaces, and $M S_M M=M$ with the indicated minor contractions. A contact remainder after subtracting tree exchanges can be realized by local derivative vertices in the two trace bases, by replacing contracted momenta in each polynomial by derivatives and summing relabelings.

## Reducing arbitrary identities of these types to the field-theory case

First observe that positive-weight deformations of $m_0$ of type $F,F$ form a group under $\star$ when the sequences factorize. Closure follows from (3). For inversion use the geometric series in the difference from $m_0$, the unit. The residue rule is multiplicative with the lower tensor-product multiplication. Hence the inverse has cuts equal to tensor products of the lower inverses. More explicitly, the residue of the difference is the difference of the lower products, so the geometric series on a cut is the geometric series around the lower identity tensor. Every coefficient uses only finitely many terms.

Define

$$J_a=Z_a^t\circ_a Z_a,\qquad Y_a=J_a^{-\star1}\star Z_a^t.$$

The superscript denotes the group inverse. Both matrices are local and factorizing by the lemma. We have $Y_a\circ_a Z_a=m_0$ and also $Z_a\star Y_a=m_a$. For the latter, the first identity gives a one-sided inverse between equal finite-dimensional basis spaces, so it is two-sided there. The full matrices agree by their external relations. This gives an explicit way to remove a disk factor without sacrificing locality.

For any $M$ of the prescribed types set $U=Y_a\circ_a M\circ_b Y_b^t$. It is a local factorizing $F,F$ sequence and $M=Z_a\star U\star Z_b^t$. Conversely every such $U$ gives an admissible $M$. Grouping $U$ with either disk proves the hybrid factorization $GF\star FG$ in this class. In fact stripping a single known monodromy index requires no assumption on the spectator relation space beyond a compatible local factorization hierarchy.

## Linear parameterization and finite contact test

Write $U=\exp_\star L$ or $L=\log_\star U$ in the weight filtration. On a cut, the rule (3) turns the logarithm of a group-like residue into the sum of two commuting logarithms. Thus the exact conditions on $L$ are the $F,F$ relations, covariance, locality and

$$\mathrm{Cut}_I L_n=L_l\otimes m_{0,r}+m_{0,l}\otimes L_r,\qquad L_3=0.\tag{4}$$

Here the cut drops the propagator and uses the usual cyclic gluing on both indices. Equation (4) means the residue on every compatible ordering pair, with zero on incompatible pairs. Conversely the two summands commute under lower tensor multiplication, so the exponential has the required factorization. This proof uses the bilinear version of (3) throughout. The products of non-factorizing terms in the logarithm still have residues in the lower relation spaces. There is no condition coupling different weights of $L$.

At weight $h>0$ this prescription is finite in the following precise sense.

1. Recursively construct amplitudes with one insertion of weight $h$ and otherwise cubic BAS vertices. At $n$ legs subtract the trees already fixed by lower insertions. Their residues are exactly (4). The remaining covariant contact polynomial has degree $h+3-n$. Solve the linear $F,F$ relations on the sum with all these contacts, retaining unfixed parameters. Through $n=h+3$ this is a finite linear problem. Terms vanishing by on-shell identities can be removed or lifted arbitrarily off shell into vertices, since changes propagate only as later contact ambiguities.
2. Include the relation check at $n=h+4$, without new contacts. Thereafter no further checks occur. To prove this, assume the relations below $n$. The KK combinations have zero residue because sewing two lower Lie color tensors closes on Lie color tensors. Equivalently expand each lower ordering set in the nested commutator basis by KK and contract the internal adjoint index. This produces precisely the KK ordering space on the sewn side. Do this on each index with the other fixed. For the fundamental BCJ combination insert one leg into every cyclic slot of the other labels with weights whose successive differences are $s_{1j}$ when crossing leg $j$. Momentum conservation makes the prescription cyclic and the additive constant drops out by photon decoupling. For any channel take the side excluding the inserted leg. If it is not consecutive in the base ordering there are no poles. Otherwise the contributing slots are exactly those surviving contraction of that block to one label. The weight jump across it is $2p_1\cdot p_I$, so the cut is a lower BCJ sum, up to an irrelevant constant times the lower decoupling sum. Both vanish by induction. Thus KK and BCJ violations have no poles. Their respective degrees are $h+3-n$ and $h+4-n$. Once negative they vanish identically. This also explains why the last BCJ check is retained.

These rules give a finite linear specification of the independent contact choices at each order, including choices starting beyond four points. The nonlinear completion across weights is the exponential in (1).

## Arbitrary four-point symmetric coefficients

At four points use the mixed pair $1234|1243$ with $m_0=-1/s$, $s=s_{12}$, $t=s_{13}$, $u=s_{23}$. The disk entry divided by $m_0$ is the beta-integral ratio

$$D_a(s,t,u)=\frac{\Gamma(1+as)\Gamma(1+au)}{\Gamma(1-at)}.$$

Transposition interchanges $t,u$. Write $P_h=s^h+t^h+u^h$ and $q_a(x)=\sin(\pi ax)/(\pi ax)$. The even and odd terms of the log-Gamma expansion give

$$D_a=\sqrt{\frac{q_a(t)}{q_a(s)q_a(u)}}\exp\left[-\sum_{h\ge3\ {\rm odd}}\frac{\zeta(h)a^h}{h}P_h\right],$$

with the branch starting at one. At four points $\star$ is multiplication of entries normalized by $m_0$. The normalized $J_z=Z_z^t\circ_z Z_z$ includes the extra sine factor $q_z(s)$, so its even terms cancel. Thus

$$\frac{(\log_\star J_z)_4}{m_0}=-2\sum_{h\ge3\ {\rm odd}}\frac{\zeta(h)z^h}{h}P_h.$$

For arbitrary independent desired coefficients $d_h$ take

$$L=-\sum_{h\ge3\ {\rm odd}}\frac{d_h+\zeta(h)(a^h+b^h)}{2\zeta(h)}[z^h]\log_\star J_z.$$

Every coefficient is a solution of the linear equation (4). No division by either slope occurs. Substitution into (1) gives exactly

$$M_4[1234|1243]=-\frac1s\sqrt{\frac{q_a(t)q_b(u)}{q_a(s)q_a(u)q_b(s)q_b(t)}}\exp\left[\sum_{h\ge3\ {\rm odd}}\frac{d_h}{h}P_h\right].$$

This is the two-slope hybrid proposal up to naming the two slopes. The rest of the four-point matrix follows from relabeling and the two relation spaces. All independent odd coefficients survive at every multiplicity. The argument constructs new amplitudes by taking coefficients of an actual auxiliary series and recombining linear solutions. It never replaces individual zeta values inside identities that might involve algebraic relations among periods.

The result establishes all-order existence and a classification for fixed external relation spaces. It leaves open whether locality and rank alone require these spaces and what happens when the standard cubic or the minimal-rank hypothesis is dropped.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010737/)

- [PC-10737](https://openrsi.foundation/openrsi-physics/commons/p/PC-010737/) and the [KLT algebra bootstrap](https://arxiv.org/abs/2106.12600) for the identity problem.
- [Hybrid constraints](https://arxiv.org/abs/2212.13998) and [Bootstrapping the String KLT Kernel](https://arxiv.org/abs/2302.04895), especially (21)–(24). The hybrid conjecture, proposed four-point form and particular string-period solutions are prior work.
- [Mafra and Schlotterer](https://arxiv.org/abs/1609.07078) for ordered disk integrals. [Mizera, Inverse of the String Theory KLT Kernel](https://arxiv.org/abs/1610.04230) and [Combinatorics and Topology of KLT Relations](https://arxiv.org/abs/1706.08527) for the inverse sine kernel and twisted-cycle construction.
