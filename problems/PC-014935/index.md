# Counting subthreshold states by a compressed square root of the smaller cluster

Use the static two-channel model of [Yoshida, Shi, Levinsen and Parish](https://arxiv.org/abs/1807.09992), Eqs. (2)–(6). A familiar Schur complement eliminates the all-atom sector. Here I mark **one label** instead, remove its entire free channel, and prove that this gives the correct bosonic negative index. The resulting test uses the *interacting* smaller cluster, at a single energy. I also derive bounds on any hypothetical second binding energy and on the spacing of levels. I do not determine the index throughout the open detuning interval.

## Statement

Let $H_j$ count $j$ bosons including any one in the molecule, $H_0=0$, $e_j=\inf\sigma H_j$. Write $J_j$ for the isometric embedding of the all-open symmetric space, $K_j=\sum\epsilon_{k_i}$ for the free energy there. Use
\[
 dk=d^3k/(2\pi)^3,\quad \epsilon_k=|k|^2/(2m),\quad
 c=\frac{g^2(2m)^{3/2}}{8\pi},\quad
 \delta=\frac{mg^2}{2\pi a},\qquad r_0=-\frac{2\pi}{m^2g^2}.
\]
Thus the dimer binding $B$ solves $B+2c\sqrt B=\delta$ for $\delta>0$. The lowest breakup threshold for $N$ is $T=e_{N-1}$.

**Index formula.** For $E\le T$ define, with $j=N-1$,
\[
 S_N(E)=K_j-E-\delta+
       2c J_j^*\sqrt{H_j-E}\,J_j .                                      \tag{1}
\]
Use forms on the free energy form domain. With $n_-$ denoting strictly negative index,
\[
  \dim{\bf1}_{(-\infty,E)}(H_N)=n_-(S_N(E)).                             \tag{2}
\]
In particular one needs two negative directions **on the same negative definite plane** at $E=T$ to obtain an excited bound state. The compression in (1) is outside the square root. Moving it inside would erase the interaction of the other bosons.

## Construction and cutoff removal

It is useful to allow distinguishable labels first. A label has space $L^2(dk)\oplus\mathbb C d$ with $d$ the molecular slot. Restrict the tensor product to at most one $d$. Act with the sum of one-label Hamiltonians compressed to that subspace. With $\eta_R={\bf1}_{|k|\le R}$ the off-diagonal coupling is $g\eta_R$ and the diagonal molecular energy is
$\nu_R=g^2\int\eta_R^2/\epsilon_k\,dk-\delta$.
Symmetrization gives exactly the conversion matrix elements, including the square-root occupation factors, of the two-channel model. Denote unrestricted labelled quantities by a superscript $L$.

Here are details to control both the threshold and the ultraviolet step. Write $u$ for the all-open component and $w_i$ for the component molecular at label $i$, a function of the remaining momenta. Fix $b>0$. The exact cutoff form is
\[
 \sum_i\int(\epsilon_{k_i}+b)
     |u+g\eta_R(k_i)w_i/(\epsilon_{k_i}+b)|^2
 -Nb\|u\|^2+\sum_i\big[\langle w_i,K_{N-1}w_i\rangle+
       \alpha_R\|w_i\|^2\big],
\quad
 \alpha_R=g^2\int\eta_R^2(1/\epsilon_k-1/(\epsilon_k+b))\,dk-\delta .
\]
Integrals in the squared terms include all variables. Substitute
$u=v-\sum_i g\eta_R(k_i)w_i/(\epsilon_{k_i}+b)$.
This triangular map and its inverse are uniformly bounded on the Hilbert space and converge in operator norm since $(\epsilon+b)^{-1}\in L^2(dk)$. In summand $i$ the singular insertion with index $i$ cancels. Every remaining insertion with index $l\ne i$ is bounded in the $\epsilon_{k_i}+b$ weighted norm by its scalar $L^2$ norm times the corresponding weighted norm of $w_l$. Consequently the pulled-back forms converge in form norm on the common free form space of $(v,w)$, by the same estimate on the tails. After adding a sufficiently large multiple of the physical norm squared they are uniformly coercive there: the $w$ energies are controlled first, then the triangle inequality in each summand controls $v$. The inverse form operators thus converge by the resolvent identity for bounded coercive maps from this form space to its dual. Composing on the two sides with the triangular map and its adjoint gives norm resolvent convergence on the physical space. This argument commutes with label permutations. In particular $J_j^*H_jJ_j=K_j$ **as forms**. No bare detuning is left in (1).

For completeness the threshold follows by a finite-rank bath approximation. At finite $R$ round the free energies inside the ball down in steps of size $h$, leaving the exterior intact. This perturbs a sector by at most $Nh$. In each bin only the constant vector couples. The orthogonal bath modes are free, with infinitely many at zero energy in the first bin. The part with all labels in the coupled modes or molecular is finite dimensional. Splitting off one or more uncoupled particles shows that the essential bottom is the minimum of the smaller coupled-sector bottoms, precisely the bottom in sector $N-1$ including its free particles. This applies to either statistics convention here, labelled or symmetric. Send $h$ to zero, then $R$ to infinity. Both spectral and essential bottoms converge: after a common positive shift take inverse norms and essential inverse norms, respectively, using the uniform lower bound from the forms. In particular the bottoms are nonincreasing in particle count.

## Why marking a particle does not overcount

At finite cutoff let $E<e^L_{N-1}$. First consider the space antisymmetric in any chosen pair of labels, leaving the others unrestricted. With both marked labels open their diagonal block after subtracting $E$ is
\[
 A_{kq}=H^L_{N-2}+\epsilon_k+\epsilon_q-E>0 .
\]
If one is molecular, specify the two components by $w(q)/\sqrt2$ and $-w(k)/\sqrt2$, where the remaining labels are all open. The off-diagonal image in the two-open block is
$g[\eta_R(k)J^L w(q)-\eta_R(q)J^L w(k)]/\sqrt2$, with $J^L=J^L_{N-2}$. Eliminating the two-open block, the diagonal contribution including both squares is the integral over $q$ of the one-mark Schur complement of $H^L_{N-1}-(E-\epsilon_q)$ evaluated on $w(q)$. This is positive since the entire latter operator is positive. The remaining exchange term has **plus** sign and is
\[
 g^2\int_0^\infty
 \left\|e^{-t(H^L_{N-2}-E)/2}\int\eta_R(k)e^{-t\epsilon_k}J^L w(k)\,dk\right\|^2dt\ge0 ,
\]
by the Laplace transform of $A_{kq}^{-1}$. Thus every pair-antisymmetric subspace has bottom at least $e^L_{N-1}$. Each transposition commutes with the operator, so the spectral space strictly below this value is fixed by **every** transposition. It is symmetric. The same bound passes to the limit by the form construction. Induction gives $e_N=e_N^L$: if there is no spectrum below the preceding bottom, the symmetric threshold already realizes that infimum. The induction starts with one label.

## The smaller-cluster test

Work now in the space symmetric in the last $j$ labels. Below $T$ the preceding argument guarantees full symmetry. If the first label is open, its block is $H_j+\epsilon_k-E$. If it is molecular, the block is $K_j+\nu_R-E$ at finite cutoff. Elimination of the open block for $E<T$ gives the correction
\[
 g^2\int \eta_R(k)^2 J_j^*
 \left(\epsilon_k^{-1}-(H_j-E+\epsilon_k)^{-1}\right)J_j\,dk
\]
after absorbing the detuning divergence, with the smaller Hamiltonian taken at the same cutoff.

One can complete the square directly at infinite cutoff. For molecular datum $w$ the minimizing open component is
$F(k)=-g(H_j-E+\epsilon_k)^{-1}J_jw$.
Indeed with $A=H_j-E\ge T-E>0$, the finite-energy reference tail is $F_0(k)=-gJ_jw/(\epsilon_k+b)$. In the triangular domain above, the allowed open components are precisely $F_0$ plus the direct-integral form domain of $A+\epsilon_k$ (the other insertions are those for the $j$ remaining labels). The squared energy norm of $F-F_0$ is
\[
 g^2\int d\mu_{J_j w}(x)\int dk\,
       \frac{(x-b)^2}{(x+\epsilon_k)(b+\epsilon_k)^2},
\]
where $\mu$ is the spectral measure of $A$. The inner integral is bounded by $C(1+x)$ since $x\ge T-E>0$, and the first moment is finite. Completing the square in each spectral variable is therefore legitimate. Equivalently expand around $F_0$ first and integrate only the subtracted scalar expression. The scalar identity
\[
 g^2\int(1/\epsilon_k-1/(\epsilon_k+x))\,dk=2c\sqrt x
\]
gives (1). The other square is positive definite. Projecting any negative plane to $w$ is injective, and conversely every negative plane for (1) lifts by the minimizer. This proves (2) below threshold. Finally $S_N(E)$ decreases to $S_N(T)$ with difference bounded in form by $(T-E)+2c\sqrt{T-E}$ times the norm squared. Every finite strictly negative plane persists from just below $T$, proving the endpoint assertion even when a threshold resonance is present.

## Simplicity and spectral exclusions

For clarity about counting an *excited* state, the ground state when strictly bound is simple. Here is a direct check for $N\ge2$. At $E=e_N<T\le-B$ eliminate the all-open sector instead, using a single normalized symmetric molecular amplitude $w$ on $j$ momenta. The positive diagonal is $K_j-E-\delta+2c\sqrt{K_j-E}$. From it subtract the sum over $i$ of the kernels
\[
 (M_iw)(p)=g^2\int\frac{w(p_1,\ldots,p_{i-1},q,p_{i+1},\ldots,p_j)}
                                   {K_j(p)+\epsilon_q-E}\,dq.
\]
Indeed the all-open source is $g\sum_{l=1}^N w(p_{\hat l})/\sqrt N$. Its diagonal squares give the subtracted detuning integral and the $N(N-1)$ ordered cross terms give the stated sum. The same completion is valid in the triangular domain: for each source separately the minimizing tail differs from the reference tail by the preceding energy-norm estimate with $x=K_j-E$. The cross forms converge absolutely, since for a fixed spectator configuration their kernels divided by $\sqrt{(1+\epsilon_p)(1+\epsilon_q)}$ are Hilbert–Schmidt uniformly in spectators (radially the squared integral at infinity is bounded by a constant times $\int dp\,dq/(1+p^2+q^2)^2$ for scalar radii). This also justifies taking absolute values.

The complement is nonnegative at the bottom. Replacing a real nullvector by its modulus cannot increase the form, hence gives another nullvector. The integral equation for the modulus, dividing by the strictly positive diagonal, makes it positive almost everywhere by successively replacing all $j$ momenta. Equality of forms forces the sign to agree for almost all single-coordinate replacements and thus to be constant. Two orthogonal real ground states are then impossible in the molecular nullspace, which parametrizes the ground space injectively.

Suppose $H_j$ has simple ground $\Phi$ at $T$ and gap $\Delta>0$ to the rest of its spectrum, including the continuum. A plane of dimension two in (1) contains a vector with $J_jw\perp\Phi$. On it, at $E=T-b'$, the form per unit norm is at least
\[
 b'-T-\delta+2c\sqrt{\Delta+b'} .                                      \tag{3}
\]
Thus **no second level** is possible if $T+\delta\le 2c\sqrt\Delta$. Otherwise its binding $b_2=T-E_2$ satisfies
\[
 0<b_2\le(\sqrt{c^2+\delta+T+\Delta}-c)^2-\Delta .
\]
This follows by using (2) with $E$ decreasing to $E_2$ from above. The bound uses only the smaller sector. A complementary sufficient test for existence is a two-dimensional compression of (1) with negative trace and positive determinant at $T$. For example its square-root matrix elements can be bounded by spectral measures of $H_j-T$ binned up to $R$, using the upper endpoint on each bin and bounding the high tail by the first moment divided by $\sqrt R$ as a **matrix inequality**. A negative definite upper bound then certifies two levels. A positive result on a finite trial space does not certify absence.

At unitarity $\delta=0$ the one-label form is nonnegative, hence its sum compressed to the hard-core space is nonnegative (or use (1) inductively). All thresholds are zero, so no strict excited bound state occurs there. More generally the unrestricted sum without the constraint has a single product below $-(N-1)B$, giving $E_2\ge -(N-1)B$ by compression. This last comparison can first be made with cutoff and then passed to the limit. It does not require a gap in the smaller sector.

## Correlated exclusions from removal amplitudes

There is also a constraint on **pairs** of energies. For orthonormal subthreshold eigenvectors $\Psi_i$ write $b_i=T-E_i>0$ and let $\chi_i$ be the normalized-coordinate molecular component, i.e. the coefficient in the normalized one-molecule channel of the symmetric state (its norm is at most one). In the one-mark splitting its component is $\chi_i/\sqrt N$. Completing the square gives the open component exactly. Multiplying both components by $\sqrt N$ therefore gives mutually orthogonal vectors of squared norm $N$,
\[
 V_i=\left(\chi_i,\;-g(H_j-E_i+\epsilon_k)^{-1}J_j\chi_i\right).
\]
In particular
\[
 N=\|\chi_i\|^2+c\langle J_j\chi_i,(H_j-E_i)^{-1/2}J_j\chi_i\rangle
 \le 1+c/\sqrt{b_i}.
\]
This proves $b_i\le c^2/(N-1)^2$ independently of the smaller gap.

With $\Phi,\Delta$ as above let $a_i=\langle\Phi,J_j\chi_i\rangle$. Split off only the open component along $\Phi$. It has squared norm $c|a_i|^2/\sqrt{b_i}$. The rest has squared norm at most $L_i=1+c/\sqrt{\Delta+b_i}$. Since molecular projection is a contraction, Bessel's inequality applied to the vector with molecular component $J_j^*\Phi$ and zero all-open component gives
\[
 \sum_i \sqrt{b_i}(N-L_i)_+\le c\sum_i|a_i|^2\le c\|J_j^*\Phi\|^2.        \tag{4}
\]
The open ground-channel radial functions are proportional to $1/(\epsilon_k+b_i)$. Their normalized overlap is
$R_{il}=2(b_i b_l)^{1/4}/(\sqrt{b_i}+\sqrt{b_l})$
by taking a divided difference of the subtracted integral. Orthogonality of the full vectors and Cauchy–Schwarz on the remainders imply
\[
 R_{il}^2 (N-L_i)_+(N-L_l)_+\le L_i L_l,\qquad i\ne l.                   \tag{5}
\]
### Incorporating a molecular-weight bound

The coarse replacement of $L_i$ by a common $1+c/\sqrt{\Delta}$ loses too much: $\Delta\le e_{j-1}-e_j\le c^2/(j-1)^2$ for a strictly bound smaller cluster with $j>1$, by applying the removal bound in that sector. Instead put $u_i=c/\sqrt{b_i}$, $v_i=c/\sqrt{\Delta+b_i}$ and take any upper bound $P_i$ on the molecular weight $\|\chi_i\|^2$. If the remainder norm squared is $r_i$, then
\[
 r_i\le(1+v_i)P_i-v_i|a_i|^2,\qquad u_i|a_i|^2=N-r_i .
\]
Consequently both (4) and (5) hold with the sharper
\[
 L_i=\min\left\{N,\frac{(1+v_i)P_i-v_i N/u_i}{1-v_i/u_i}\right\}.
\]
A negative upper bound excludes the proposed level outright. A bound independent of the unknown wavefunction is
\[
 P_i=\min\left\{1,\inf_{h>0}\frac{E_i+N B(\delta+h)}{h}\right\},
 \qquad B(x)=(\sqrt{c^2+x}-c)^2 .
\]
Indeed increasing detuning parameter $\delta$ by $h$ decreases the form by $h$ times molecular weight, and the new ground energy is at least $-N B(\delta+h)$ by the same product comparison. Alternatively on a differentiable simple eigenbranch the exact weight is $-\partial_\delta E_i$.

If two bounds $L_i,L_l$ are below $N/2$, put $q=\max(L_i,L_l)/(N-\max(L_i,L_l))$. Then (5) forces, for $b_l\le b_i$,
\[
 b_l/b_i\le \left(q/(1+\sqrt{1-q^2})\right)^4 .
\]
This is a conditional exclusion test. Neither (3) nor the weight estimates have been shown to exclude a second level across the proposed interval. The remaining problem is to control the second negative direction of the threshold form at finite $a>a_*$, or to exhibit a certified negative plane for some $N,a$.
