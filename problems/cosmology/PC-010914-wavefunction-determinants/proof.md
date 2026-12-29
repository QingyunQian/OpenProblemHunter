# Finite determinant formulas for de Sitter MHV gluons and gravitons

## Result and conventions

The formula here is a **single cofactor of a sparse matrix**. Its entries involve only the external data, differentiation of explicit local functions at zero, and finite polynomial operations. There are no radial or spectral integrals in the formula. It works also outside the MHV sector. The size bound below is exponential for gluons and $o(n!\,c^n)$ for every fixed $c>0$ for gravitons. These are large determinants. No polynomial size claim is intended.

Use coefficients of $\log\Psi$, i.e. mixed derivatives in distinct external sources, suppress the momentum delta function, and select the single trace in the indicated cyclic order for Yang–Mills. Flip the overall sign if defining coefficients by $\log\Psi=-\sum\psi_n\varphi^n/n!$. Use spatial Fourier convention $\partial_i=i k_i$. In Euclidean AdS use $z>0$, and write $q_S=|\sum_{i\in S}\mathbf k_i|$, $k_i=|\mathbf k_i|$. First take generic real nonzero momenta with no accidental parallel subset sums, then use continuation. Only disjoint nonempty unions with a proper total set of size at most $n-2$ occur in internal radial inversions. We work with $n\ge3$.

Choose unit transverse circular vectors $e^\pm(\mathbf k)$ with $i\hat{\mathbf k}\times e^\pm=\pm e^\pm$, $(e^\pm)^*=e^\mp$. For the requested formulas select $e^-$ on the two negative legs and $e^+$ elsewhere. Use $e^\pm\otimes e^\pm$ for gravity. These conventions fix the helicity normalization up to the ordinary external phases. All intermediate polarization components can instead use real orthonormal transverse or transverse traceless (TT) bases.

The Euclidean functional is minus the renormalized Euclidean action. For the expanding de Sitter wavefunction use the regular continuation $\eta=i z$, $L^2\to-H^{-2}$ with $L$ the AdS radius. This selects $(1-i k\eta)e^{ik\eta}$ for a Dirichlet graviton and $e^{ik\eta}$ for a gluon. Keep the finite nonlocal answer with minimal boundary subtraction. Local boundary terms in other schemes should be added in that scheme.

## Two explicit local functions

Include the indicated overall constants in both the Hessian and the vertices. The following densities have flat coordinate measure $dz\,d^3x$.

**Yang–Mills.** Use spatial Coulomb gauge with transverse $A_i$ and auxiliary $A_z$. The function is
$$
 {\cal L}=-\frac{1}{4g_{\rm YM}^2} F^a_{\mu\nu} F^a_{\mu\nu},\qquad
 F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu-i[A_\mu,A_\nu].
$$
Use Hermitian generators with $\operatorname{tr}T^aT^b=\delta^{ab}$ and take the trace coefficients with this convention. The conformal factors cancel in four bulk dimensions. One can work in the free associative color algebra and take the desired cyclic word at the root. This gives the usual single-trace tree coefficient since commutators decouple the central generator.

**Gravity.** Use flat spatial TT gauge for the logarithmic tensor $h$. In Euclidean radial ADM notation take induced metric $L^2 z^{-2} g$, $g=\exp h$, lapse $L A/z$, shift $z b^i$ and $A=1+z^2 a$. Define
$$
 Q=\tfrac12 g^{-1}(g'-z{\cal L}_{b}g),\qquad
 {\cal L}=\frac{M_{\rm Pl}^2 L^2}{2}\, z^{-2}
 \left[A R[g]+\frac{6 z^2 a^2+4za\,{\rm tr}Q+
 ({\rm tr}Q)^2-{\rm tr}(Q^2)}{A}\right].                    \tag{1}
$$
Here the Lie derivative is spatial, prime denotes $\partial_z$, and $R[g]$ is the scalar curvature of the three-metric $g$, with $R_{ij}=\partial_k\Gamma^k_{ij}-\partial_j\Gamma^k_{ik}+\Gamma^k_{kl}\Gamma^l_{ij}-\Gamma^k_{jl}\Gamma^l_{ik}$. These definitions are local closed expressions even at high valence.

To verify (1), include the Gibbons–Hawking term. The radial Einstein density uses $R[\gamma]+K^2-K^i_jK^j_i+6/L^2$ with $K^i_j=(-\delta^i_j+zQ^i_j)/(LA)$. The nondifferentiated lapse combination $6(A+1/A)$ is $12+6(A-1)^2/A$. The term $-4z\,{\rm tr}Q$ without lapse is a spatial divergence because $\det g=1$, and the constant removes the background volume. This gives (1). The remaining intrinsic curvature counterterm removes the radial power divergence as specified below. Transversality and tracelessness fix the four diffeomorphisms perturbatively at nonzero spatial momentum. At the linear level the spatial changes give the symmetrized gradient, while radial displacement gives a trace. Their projection onto divergence and trace is invertible for $q\ne0$ after the radial displacement is scaled by $z$. The same linear operator fixes successive perturbative orders. The lapse and shift are retained, so both constraints are imposed. The boundary datum in this convention is the transverse traceless logarithm of the spatial metric. If the metric perturbation itself is used as source, the nonlinear source map must be included.

## Elementary modes and linear inverses

The singletons are the specified polarizations times $e^{-kz}$ for gluons or $(1+kz)e^{-kz}$ for gravitons, with auxiliary components zero. Each internal letter has a set $S$, $2\le |S|\le n-2$, a field component, and a partition $\pi$ of $S$ giving
$$
                     E_\pi=\sum_{B\in\pi}q_B .
$$
For color ordering use contiguous intervals and interval partitions. All modes carry the spatial momentum of $S$. For Yang–Mills the three components use $e^{-E_\pi z}$. For gravity the two tensor components use
$$
 (1+E_\pi z)e^{-E_\pi z},\qquad z^j e^{-E_\pi z}\quad(2\le j\le D_S),
 \qquad D_S=16|S|-14.
$$
The four auxiliary components use $z^j e^{-E_\pi z}$ for $0\le j\le D_S$. Degrees unused by an entry have coefficient zero.

Here are the inverses of the quadratic Euler operators $\mathcal H$ of the densities. Suppress the common prefactors $g_{\rm YM}^{-2}$ and $M_{\rm Pl}^2L^2/2$ respectively when listing these operators.

* On transverse gluons $\mathcal H=\partial_z^2-q^2$ and on $A_z$ it is $-q^2$. The transverse inverse on an exponential is
$$
         \frac{e^{-Ez}-e^{-qz}}{E^2-q^2}.
$$
* The tensor operator is $\tfrac12 z^{-2}L_q$, $L_q=\partial_z^2-2\partial_z/z-q^2$. Indeed the quadratic TT density is $-z^{-2}(h'_{ij}h'_{ij}+\partial_k h_{ij}\partial_k h_{ij})/4$ up to spatial divergences. The auxiliary quadratic density is
$$
 6a^2-4a\,\partial_i b_i+(\partial_i b_i)^2-
             \partial_{(i}b_{j)}\partial_{(i}b_{j)} .
$$
Its transverse Hessian is $-q^2$ and the $(a,b_\parallel)$ Hessian in a common longitudinal direction is $\left(\begin{smallmatrix}12&-4iq\\4iq&0\end{smallmatrix}\right)$. Take their ordinary matrix inverses. There is no mixing with TT at quadratic order.
* For the TT inverse multiply the source by $2z^2$ and strip the exponential. In the basis $p_1=1+Ez,\ p_j=z^j$ for $j\ge2$ take the matrix $T$ whose column $j$ is the coefficient vector of
$$
       [(\partial_z-E)^2-2(\partial_z-E)/z-q^2]p_j .
$$
For a source vector $w$ set $d=\operatorname{adj}(T)w/(E^2-q^2)^{D_S}$. The answer is
$$
        e^{-Ez}\sum_{j=1}^{D_S}d_j p_j(z)
           - d_1 (1+qz)e^{-qz}.                            \tag{2}
$$
$T$ is triangular with diagonal $E^2-q^2$. Its image has first polynomial coefficient $E$ times its constant because the coefficient linear in $z$ of $L_q f$ vanishes when $f'(0)=0$ and $f$ is regular. These inverses impose zero induced Dirichlet data and regularity at infinity. Every source here has at least two children, so its exponent, the sum from their disjoint partitions, exceeds $q$ at generic momenta.

For clarity, the finite space is closed on the sources used by (2). Every input tensor has zero derivative at zero, separately at each exponent. Thus $Q=O(z)$, and $A-1=O(z^2)$. After multiplying the tensor Euler equation by $z^2$, undifferentiated radial variations of the curvature term have zero derivative at zero. Products involving two $Q$ factors or $za Q$ are $O(z^2)$. A variation of $h'$ gives a term of the form $(\partial_z-2/z)(z C(z))$ with no linear term. This proves the requisite property of the tensor source. Auxiliary variations have no negative powers because each division of $Q$ by $z$ is regular. The same observations show that the root density after removing $z^{-2}$ has zero derivative at zero.

For a vertex with $k\ge2$ input fields, a conservative bound on the increase over the sum of input polynomial degrees is $2(k+1)+6$. Indeed each lapse insertion supplies at most $z^2$, each shift at most $z$, the two $Q$ factors use at most two shifts, and differentiation does not raise degree. The two powers for clearing the tensor equation are included in the slack. Since $14(k-1)\ge2(k+1)+6$ for $k\ge2$, $D_S$ bounds the output degree on all inputs. Singletons need only degree one. Thus a degree cutoff inside an entry never requires information about a subtree.

## Root evaluation and the cofactor

Write $\mathcal L_I$ for the part of the density of degree at least three, and $\mathcal E_I$ for its ordinary Euler derivative, projected to the stated field components. Both are specified by the displayed densities, with integrations by parts in the Euler derivative performed algebraically. Use two types of entry on a list $C$ of letters with disjoint sets.

1. For a letter $\lambda$ on their union, let $B_{\lambda,C}$ be the coefficient of its mode in
$$
       -\mathcal H^{-1}
        \left[\prod_{j\in C}t_j\right]\mathcal E_I
                       \left(\sum_{j\in C}t_j f_j\right),   \tag{3}
$$
where $f_j$ is the elementary letter mode and the brackets extract the squarefree monomial. The forced exponent is labelled by the union of child partitions, and the homogeneous correction by the one-block partition. In Yang–Mills retain the concatenated word in its specified order. All inverses in (3) are the algebraic ones above.
2. Distinguish leg $n$. For $C$ covering $1,\ldots,n-1$ define
$$
 R_C=\mathscr R\left[t_n\prod_{j\in C}t_j\right]\mathcal L_I
                   \left(t_n f_n+\sum_{j\in C}t_j f_j\right).       \tag{4}
$$
Use the cyclic trace coefficient at this step. The linear functional $\mathscr R$ maps $e^{-Ez}$ to $1/E$ in Yang–Mills and in gravity maps
$$
 z^{-2}e^{-Ez}\sum P_j z^j\longmapsto
          -E P_0+\sum_{j\ge2}(j-2)!\, E^{1-j}P_j .         \tag{5}
$$
Indeed $P_1=E P_0$ and the first pair is $-P_0\,\partial_z(e^{-Ez}/z)$. The finite part after subtracting $P_0/\epsilon$ is $-E P_0$. The other terms are elementary gamma integrals. The intrinsic curvature counterterm has no further finite part since the metric has zero first radial derivative. Equations (3)–(5) involve only explicit elementary modes.

Use the following matrix indices. The first is a source $o$. All others are partitions of $1,\ldots,n-1$ into at least two blocks, each block labelled by one of its letters. Singletons have their unique external letter. The final index $f$ is the all-singleton partition. Order by increasing block count. In color ordering all partitions respect the linear order after cutting at leg $n$.

Define a strictly upper triangular matrix $U$ by
$$
 U_{o,C}=R_C,\qquad
 U_{P,P'}= B_{\lambda,C}
$$
if $P'$ replaces the **first nonsingleton** $\lambda$ of $P$ (ordered by smallest external label) by the $k\ge2$ letters of $C$, leaving the other letters unchanged. All remaining entries vanish. The answer in both theories is
$$
             \boxed{\displaystyle\psi_n=\operatorname{cof}_{f,o}(1-U)} .   \tag{6}
$$
Here the signed cofactor deletes row $f$ and column $o$. There are no recursively specified entries in this matrix.

## Proof of the formula

Consider arbitrary squarefree external source variables on the first $n-1$ legs. In the power series of the Dirichlet solution, the non-singleton coefficient on any proper subset $S$ solves the linearized equation with zero boundary data, with the negative interaction Euler derivative as source. Distinct powers in that derivative giving the specified label set are exactly partitions of $S$, with the mixed coefficient in (3). In the free color algebra every contributing product is a concatenation of successive subwords. There is no permutation factorial missing because the mixed coefficient already symmetrizes the assignments in a scalar monomial. For example a vertex $v h^3/3!$ gives $v$ at three distinct letters. Formula (2) and its vector counterpart ensure that the elementary mode basis represents the exact solution of each of these linear equations.

To differentiate the on-shell functional with respect to the final boundary source, vary the field by the free mode $f_n$. Any correction to this variation has zero boundary value and has zero first variation on the stationary solution. The auxiliary fields impose their own equations. The quadratic pairing of $f_n$ with any nonlinear correction vanishes by moving the Hessian onto $f_n$, since the other argument has zero Dirichlet data. In gravity the boundary term scales as $z^{-2}O(z)O(z^2)=O(z)$, and the counterterm variation from such a correction vanishes as well. Thus for $n\ge3$ only (4) is needed. In particular no inverse with the full $n-1$ set is required.

For any partition index $P$ take the product of the pertinent solution-mode coefficients, taking a singleton factor to be one. Its value equals the sum against row $P$ of $U$ of the new products, by applying the just-proved equation to only the first nonsingleton. This deterministic choice avoids counting different orders of expanding independent factors. The last product is one. At $o$ take the desired answer, which satisfies the analogous row equation by (4). The vector of all these values therefore equals $(1-U)^{-1}\mathbf e_f$. Its first component is (6) since $\det(1-U)=1$. This proves the identity. The nonlinear solution was used only to establish the formula. None of its coefficients are inputs to (6).

### Size

Count explicitly specified scalar entries and the arithmetic needed for their local vertices, without expanding a determinant into permutations. In the planar case one block of length $j\ge2$ has $3\cdot2^{j-1}$ labels. A singleton has one. The auxiliary field has no homogeneous correction. Retain only the $2$ transverse letters at the one-block exponent since (3) cannot create an auxiliary homogeneous term. This removes one label per nonsingleton block and gives
$$
       B(x)=x+\frac{6x^2}{1-2x}-\frac{x^2}{1-x},
       \qquad B(1/4)=11/12<1.
$$
Deleting those zero letters changes no cofactor value, by the row-equation proof. Thus the planar index count is $O(\lambda^n)$ with some $\lambda<4$. For each child state there are only polynomially many possible incoming merges, since a vertex has at most three children and the parent exponent is either their union or its own homogeneous one. The root has the same valence bound. This is exponentially smaller even than the number of planar cubic trees, of order $4^n/n^{3/2}$ up to constants.

In gravity an uncolored two-level set partition consists of blocks and partitions within each block. Its exponential generating function, allowing the empty partition, is
$$
           \exp\big(\exp(e^x-1)-1\big).
$$
It is entire. The component and degree choices increase the count by at most $C^n$, since the product over blocks of $C|S|$ is at most exponential. For each child state any subset can be merged, with only polynomial choices of parent degree and component and two possible exponent labels. The cost per entry is bounded by a polynomial times $2^n$. To see this, strip the known exponential and use jets of the fields at a point, including spatial and radial derivatives. For the coefficient of $k$ distinct letters in a local function $F$, use
$$
 \sum_{J\subseteq [k]}(-1)^{k-|J|}
      [t^k] F\left(t\sum_{j\in J}\operatorname{jet}(f_j)\right).
$$
Here the jets have the exponentials stripped separately, as every target term uses each once. In the Euler derivative take total derivatives before stripping. The univariate extraction uses only truncated matrix exponential, inverse and polynomial operations of polynomial cost. This avoids an implicit sum over all orderings of a high-valence graviton vertex. Because the generating function is entire, even with these exponential factors the size is $o(n! c^n)$ for each fixed $c>0$, smaller than the labelled cubic count $(2n-5)!!$. The sparse unit triangular cofactor in either theory can be evaluated with work linear in its nonzero entries after construction, by triangular solution. The formula is an explicit determinant with a size bound, not a claim that a direct permutation expansion is efficient.

## Low points, cuts and total energy

Here are checks at the level of complete tensor functions. Write $V_j$ for the polarized degree-$j$ vertices of the displayed densities, with the radial operation (5) or the corresponding Yang–Mills evaluation at the root. A contraction $G$ denotes the elementary Hessian inverse between vertices, with its auxiliary terms included. Equations (3)–(6) give
$$
 \begin{aligned}
 \psi_3 &= V_3,\\
 \psi_4 &= V_4-\sum_{2|2} V_3 G V_3,\\
 \psi_5 &= V_5-\sum_{2|3} V_3 G V_4
                  +\sum_{2|1|2} V_3 G V_3 G V_3 .
 \end{aligned}
$$
Each term contains the indicated free external modes. The sums have respectively 3, 10 and 15 assignments for gravity, with the two equal-size end groups unordered. In Yang–Mills keep the cyclically allowed assignments (2, 5 and 5) and $V_5=0$. These are the Einstein and standard Yang–Mills contact and exchange expressions with the complete constraint contributions. This is an equality before choosing helicities or kinematics. For example with three tensor legs the cubic kinetic trace correction is a trace against a commutator and vanishes. The spatial-curvature vertex has radial multiplier
$$
 -E+\frac{k_1k_2+k_2k_3+k_3k_1}{E}
       +\frac{k_1k_2k_3}{E^2},\qquad E=k_1+k_2+k_3 .
$$
For gluons the corresponding spatial cubic multiplier is $1/E$. For transverse gluon exchange with incident pair energies $A,B$, the root inversion with the interaction minus sign gives
$$
 \frac{1/(B+q)-1/(A+B)}{A^2-q^2}
             =\frac1{(A+B)(A+q)(B+q)} .
$$
The auxiliary exchange is instantaneous and combines with the quartic vertex. The analogous tensor exchange uses (2), with the lapse and shift fixed by the same quadratic constraint equations as the ADM calculation of the graviton trispectrum. Equality to the complete tree functional proves equality to the ordinary three-, four- and five-point results in common source and subtraction conventions, including the semilocal terms from any source change. The verifier checks radial identities and low-point combinatorics. It does not substitute all published helicity expressions numerically.

For an additional check the gluon script compares (6) with a cyclic calculation that needs only the quadratic response $y$ to the linear field $x$. Write $S_j$ for the homogeneous degree-$j$ action. The response satisfies $\mathcal H y=-S_3'(x)$. Stationarity cancels terms involving higher responses through degree five. Thus the reference cubic is $S_3(x)$, the quartic is $S_4(x)+S_3'(x)y/2$, and the quintic is $S_4'(x)y+S_3''(x)[y,y]/2$. In a fixed cyclic word these are sums over cyclic cuts into singletons and adjacent pairs, including a pair across the end of the word. This computation uses the cubic trace variation and a spatial projector directly. The other calculation builds the ordered Euler rows, including three-leg responses, and evaluates the signed dense minor. The code and numerical values are in [helicity.py](helicity.py) and [helicity.txt](helicity.txt).

The same identity proves all compatible cuts. More explicitly the Dirichlet inverse of the transverse vector operator has kernel $-\sinh(qz_<)e^{-qz_>}/q$. Its difference at $q$ and $-q$ is $2\sinh(qz)\sinh(qw)/q$. For tensors put $K_q(z)=(1+qz)e^{-qz}$ and $N_q=K_q-K_{-q}$. The Wronskian $W(K_q,K_{-q})=-2q^3z^2$ gives the kernel $-N_q(z_<)K_q(z_>)/q^3$ for the listed tensor Hessian and difference $-N_q(z)N_q(w)/q^3$. Here $z_<,z_>$ are the smaller and larger of $z,w$, and common action prefactors are suppressed. The auxiliary inverses have no propagating discontinuity. Thus cutting an internal line replaces its kernel by a product of the two exterior solutions with the inverse quadratic normalization and physical polarization sum. Iterating gives simultaneous compatible cuts. Contact terms retained in (4) are required by this same Dirichlet functional.

Finally apply the tree flat-space residue identity of Raju, §5, to the now established equality with that functional. For unit-normalized external profiles the Yang–Mills pole is $E_T^{-1}$, and gravity has the leading factor
$$
              \Gamma(n-1)\prod_i k_i / E_T^{n-1},
              \qquad E_T=\sum_i k_i .
$$
In the Euclidean convention the remaining coefficient is the corresponding continued flat-space tree tensor with the same vertex and field normalization, up to the choice of overall scattering $i$ and the displayed radius factor for gravity. The power follows also from the large common radial translation of the vertices. Each external tensor gives $k_i z$, the net gravity vertex and propagator weights give $z^{-2}$ for a tree, and the vector theory is conformally flat. Nonlinear changes of boundary sources give lower-point semilocal terms without this generic total-energy pole. On two negative helicities the flat tensors are precisely the MHV amplitudes. This argument uses the flat-space limit as a check, with no flat amplitude supplied to the determinant.
