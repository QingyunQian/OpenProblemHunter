# The joint full-trapping exponent of nested singlets

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

**Theorem.** For the finite metric and probability of [PC-90285, proposal #2680](https://github.com/OpenRSI-Foundation/physics-commons/issues/2680),
$$
 \lim_{\substack{a\downarrow0\\ma\to\infty}}
 \frac{-\log F_m(a^2)}{ma}=\sqrt{3/2}.
$$
Here $a=\sqrt\delta$ uses the delay across one spacing. All logarithms are natural.

**Attribution.** The proposers' [pinned analysis](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/a788c5f59c2d778069733ddb52d86049903b7a5c/nestdelay) gives folding, the finite-degree Gaussian limit, the radial cutoff, the large-parameter Brownian estimate and the lower bound on the exponent. I use these ideas and give details of both directions below. The missing direction is a lower bound on the probability at arbitrary joint scales. The new step is to glue positive block trials by restricting *cumulative* endpoint spins. The restriction retains a fixed fraction of trace per junction, and the letters from earlier blocks can be estimated without commuting the junction projections past local words.

## 1. Folded form and word bounds

Write $\tau$ for normalized trace, $\|T\|_2^2=\tau(T^*T)$, and $J_j$ for the vector sum of the first $j$ spin-$1/2$ operators (Pauli matrices divided by two), with $J_j^-=J_j^x-iJ_j^y$. Reverse the right half. The map $T\mapsto(T\otimes I)\Omega_m$ is isometric since the left marginal is maximally mixed. The singlet space corresponds to matrices invariant under simultaneous rotations of the $m$ spins. The overlap with $\Omega_m$ is $\tau(T)$. Thus
$$
 F_m(a^2)=\sup_{T\ne0,\ {\rm invariant}}\frac{|\tau(T)|^2}{\mathcal D(T)}.       \tag{1}
$$
Here $\mathcal D$ is the following word sum. Letters are left multiplications by $J_j^-$ for $1\le j\le m$ and right multiplications by $J_j^-$ for $1\le j<m$. For every ordered word of length $p$ apply its letters to $T$ and include its squared norm with weight $a^{2p}/p!$, including the empty word. Indeed a prefix past the middle can be replaced by minus its complementary suffix since the total lowering kills the singlet and commutes with all lowerings. Moving this suffix across the singlet pairs cancels that minus sign. This works within products. We sum over all lengths, as the original words longer than $m$ vanish on singlets. The folded sum defines a positive quadratic form on all matrices, equal to the required one on invariant matrices. We may add the missing right endpoint for any upper estimate of the denominator.

For a list of prefixes within a block define
$$
 X_\pm(t)=\sum_{p\ge0}\frac{t^p}{p!}
 \sum_{j_1,\ldots,j_p} A_\pm^* A_\pm,\qquad
 A_\pm=J_{j_1}^\pm\cdots J_{j_p}^\pm .
$$
The sums include the full block endpoint. Left words give $X_-$, right words give $X_+$ because their adjoints occur in reverse order in the norm. The factorials separate for distinct lists by counting shuffles.

Write $R_j=(J_j^2+1/4)^{1/2}$, using $J_j^2$ for the Casimir. Its value on spin $s$ is $s+1/2$. Nested Casimirs commute. In either sign
$$
 A_\pm^* A_\pm\ \le\ \prod_i R_{j_i}^2 .                         \tag{2}
$$
In fact put the shortest prefix leftmost using commutation of like signs. Bound its squared action by $R_j^2$ by the spin ladder formula. This Casimir commutes with all the remaining, larger prefixes. Repeat. We will use (2) on local prefixes and separately on prefixes ending at junctions.

## 2. A finite gluing inequality

Partition the $m$ spins into $b$ successive blocks of lengths $l_i$. Fix an integer $S\ge1$ and $\epsilon>0$. In each block take a positive semidefinite rotation-invariant matrix $Q_i$ supported on total spins $\le S$. Write $Q=\bigotimes_i Q_i$. Let $P$ be the product of the spectral projections onto spins $\le S$ of the cumulative prefixes ending at every block boundary, including the last. These commute with one another and with $Q$, since each $Q_i$ commutes with all three components of its block total. Use
$$
 T=QP=Q^{1/2}P Q^{1/2}.
$$

**Trace retained.** We have
$$
 \tau(T)\ge 4^{-b}\prod_i\tau_i(Q_i).                          \tag{3}
$$
Indeed in the product state weighted by $Q$, condition on successive spins. Adding a fresh invariant block of spin $t$ to the current spin $s$ gives spin $u=|s-t|,\ldots,s+t$ with probability $(2u+1)/[(2s+1)(2t+1)]$. This follows from the tensor product decomposition and the maximally mixed irrep factors, including after earlier invariant projections. Arbitrary multiplicity weights only mix such transitions. Let $v=\max(s,t)\le S$ and $w=\min(s,t)$. There are $\lfloor w\rfloor+1$ allowed values from $v-w$ through $v-w+\lfloor w\rfloor$ alone. Their number is at least $(2w+1)/2$ and their mean dimension is $2v-2w+1+\lfloor w\rfloor\ge (2v+1)/2$ (spins are half-integral). This gives the bound at every step.

**Cost of previous spins.** Put $t=(1+\epsilon)a^2$ and $t'=(1+1/\epsilon)a^2$. We claim
$$
 \mathcal D(T)\le
 e^{2mt'(S+1/2)^2}
 \prod_i\left[
 \tau_i(X_{i,-}(t) Q_i X_{i,-}(t) Q_i)
 \tau_i(X_{i,+}(t) Q_i X_{i,+}(t) Q_i)
 \right]^{1/2}.                                                \tag{4}
$$
First add the missing right endpoint. Each prefix is a local prefix plus the total of all preceding blocks. For every letter of every word use
$\|u+v\|^2\le(1+\epsilon)\|u\|^2+(1+1/\epsilon)\|v\|^2$,
with the local part first. Iterating by multilinearity produces separate local and previous-prefix lists with weights $t,t'$. Every entry of each list is retained, including repetitions. The shuffle count is exact because all the lowering operators commute.

For fixed previous-prefix words $U,V$ on the left and right, write the output with local words $A,B$ as
$$
 A U T V B=A Q^{1/2}D Q^{1/2}B,\qquad D=U P V.
$$
Here $U,V$ commute with $Q$. By (2) applied to $U$ and $V^*$,
$$
 \|D\|_{\rm op}\le \|UP\|_{\rm op}\|PV\|_{\rm op}
 \le (S+1/2)^{|U|+|V|}.
$$
Summing the local squared norms with their weights gives
$\tau(D^* H_- D H_+)$, with
$H_\pm=Q^{1/2}(\bigotimes_i X_{i,\pm}(t))Q^{1/2}$.
By Hilbert–Schmidt Cauchy–Schwarz this is at most
$\|D\|_{\rm op}^2\|H_-\|_2\|H_+\|_2$.
Summing both previous-prefix lists, each with $m$ possible entries, gives (4). No invariance of the range of $P$ under local lowering is needed.

**Local choice.** Within block $i$ choose a rotation-invariant projection $E_i$ restricting its total spin to $\le S$ and possibly imposing additional radial cutoffs. Suppress $i$. On its range let
$$
 Y_\pm=E X_\pm(t) E,\qquad
 H=\int_{\mathrm{SU}(2)} U Y_-^2 U^*\,dU,\qquad Q_i=H^{-1}
                                                                  \tag{5}
$$
with normalized Haar measure in the block representation, extending the inverse by zero off $E$. Since $Y_\pm\ge E$, the inverse is well defined on the range. Rotation by $\pi$ about the first axis exchanges the signs, so the same $H$ results from either sign. For either one,
$$
 \tau_i(X_\pm Q_i X_\pm Q_i)
 =\tau_i(Y_\pm Q_i Y_\pm Q_i)
 \le\tau_i(Y_\pm^2 Q_i^2)=\tau_i(H Q_i^2)=\tau_i(Q_i).
$$
The inequality follows by expanding the squared Hilbert–Schmidt norm of the commutator. With $q_i=\tau_i(Q_i)$ we conclude from (1), (3), (4) that
$$
 \boxed{ F_m(a^2)\ \ge\ 16^{-b}
 e^{-2m(1+1/\epsilon)a^2(S+1/2)^2}\prod_i q_i .}                \tag{6}
$$
A zero factor makes the bound trivial. We next compute the positive limiting factors.

## 3. One block at fixed scale

Fix $C,\eta,\epsilon>0$. Let $a\downarrow0$, $la\to C$, $S=\lfloor\eta/\sqrt a\rfloor$, $D=C\sqrt{1+\epsilon}$. Use (5) on a block of length $l$ with the simultaneous cutoff
$$
 E=\mathbf1_{\{R_l\le S+1/2\}}\,
   \mathbf1_{\{A_l\le K\}},\qquad A_l=\frac4{l^2}\sum_{j=1}^l R_j^2.
$$
Let $B$ be standard three-dimensional Brownian motion on $[0,1]$,
$A=\int_0^1 |B(u)|^2\,du$, $Z_n=\frac12\int_0^1(|B|^2-(n\cdot B)^2)\,du$ for a unit vector $n$, and
$$
 h_D(B)=\int_{S^2}\exp(D^2 Z_n)\,d\nu(n)
$$
for uniform probability $\nu$. At continuity points $K$ of the law of $A$,
$$
 q_l\ \longrightarrow\
 \mathbb E\frac{\mathbf1_{\{|B(1)|\le 2\eta/\sqrt C,\, A\le K\}}}{h_D(B)}.
                                                                    \tag{7}
$$

Here are details justifying (7), in particular the inverse in (5).

1. For the three components of $2J_{\lfloor lu\rfloor}/\sqrt l$, every fixed ordered trace moment converges to the corresponding Brownian moment. In the site expansion a singleton site gives zero, and the surviving leading assignments pair equal sites. The two Pauli factors at a paired site have normalized trace $\delta_{\alpha\beta}$, and summing its location gives the smaller of the two times in the limit. Terms with fewer sites are $O(l^{-1/2})$ or smaller after normalization. This argument is uniform in times for fixed degree, so it covers normalized Riemann sums, products and fixed rotation averages. In particular all fixed moments of the commuting pair $(A_l,4R_l^2/l)$ converge to those of $(A,|B(1)|^2)$.
2. The limiting pair has an exponential moment near zero (use Jensen for the integral and Gaussian tails). Thus moments determine its law, and polynomials are dense in every finite $L^p$, $1<p<\infty$, by duality and analyticity of a Laplace transform near zero. Approximate the indicator in (7) by such polynomials. The errors in the corresponding trace $L^p$ norms converge to the limiting errors by weak convergence, zero boundary probability and uniform integrability from higher moments. This also handles the moving endpoint threshold. Trace Hölder and the higher fixed moments in step 1 permit finitely many insertions of $E$ in any of those products, without moving $E$ through other factors.
3. In $Y_\pm=E X_\pm(t)E$ the operator norm of the order-$p$ term is at most $(tl^2 K/4)^p/p!$ by (2). Indeed the sum of the commuting majorants is $(\sum_j R_j^2)^p$. Hence truncation is uniform for fixed $C,\epsilon,K$. At fixed orders the preceding trace calculation sends one squared ladder factor at axis $n$, divided by $l$, to $(|B(u)|^2-(n\cdot B(u))^2)/4$. The sum over its index gives another factor $l$. Thus the symbol of a single compressed $X$ is the cutoff times $\exp(D^2 Z_n/2)$. Both signs have the same limit. Squaring before Haar averaging gives the cutoff times $h_D$. More precisely, for each positive integer $r$, $\tau_l(H^r)$ tends to the expectation of the cutoff times $h_D^r$ by applying the calculation to $r$ rotation integrals and removing the uniform truncation.
4. The spectrum on $E$ lies in $[1,\exp(tl^2 K/2)]$, with zero on its complement. Approximate the inverse on this fixed bounded positive interval, extended as zero at zero, by polynomials on the separated spectrum. Step 3 gives (7). In particular no uncontrolled uncut exponential moment is required.

## 4. Endpoint restriction and large block parameter

As $K\uparrow\infty$ the right side of (7) increases to
$$
 q(C)=\mathbb E\frac{\mathbf1_{\{|B(1)|\le 2\eta/\sqrt C\}}}{h_D(B)} .
$$
The small endpoint window costs no leading exponential term at fixed $\eta,\epsilon>0$. To see this, use the Gaussian tilt
$$
 d\mathbb P_* = L^{-1}e^{-D^2 A/3}d\mathbb P,\qquad
 L=(\cosh\omega)^{-3/2},\qquad \omega=\sqrt{2/3}\,D .
$$
Indeed the Brownian covariance has eigenfunctions $\sqrt2\sin((j-1/2)\pi u)$ and eigenvalues $((j-1/2)\pi)^{-2}$, as follows by differentiating its kernel, with zero value at zero and zero derivative at one. Gaussian integration and the product for cosh give $L$. The three coordinates under the tilt have independent coefficients of variances
$$
 d_j=\big((j-1/2)^2\pi^2+\omega^2\big)^{-1}.
$$
Each endpoint has variance $2\sum_j d_j=O(D^{-1})$ for $D\ge1$. The endpoint expansion is valid in mean square, also under the tilt by its bounded density at each fixed $D$. Consequently the endpoint event $J$ defining $q(C)$ has tilted probability bounded below by some $p_{\eta,\epsilon}>0$ for large $C$.

Put $M=\int_0^1 BB^T\,du$, $M_0=M-I A/3$. Then $h_D\le \exp(D^2 A/3+D^2\|M_0\|_F/2)$. The tilted mean of $M$ is scalar and
$\mathbb E_*\|M_0\|_F^2\le12\sum_j d_j^2=O(D^{-3})$ by the variances of independent Gaussian products. Both sum bounds follow by integral comparison. Conditional Jensen therefore gives
$$
 q(C)\ge L\,\mathbb P_*(J)
 \exp\left[-\frac{D^2}2
 \sqrt{\mathbb E_*\|M_0\|_F^2/\mathbb P_*(J)}\right].
$$
Thus
$$
 \limsup_{C\to\infty} -C^{-1}\log q(C)
 \ \le\ \sqrt{3/2}\sqrt{1+\epsilon}.                              \tag{8}
$$

Now take **any** sequence in the theorem. At fixed $C,\epsilon,\eta,K$ use $b=\lfloor ma/C\rfloor$ blocks whose lengths differ by at most one. Eventually $b\ge1$, $b/(ma)\to1/C$, and either block length satisfies $la\to C$. For large enough fixed $K$ the limit in (7) is positive. Taking logs of (6), passing to the joint limit first, then sending $K$ to infinity through continuity points, yields
$$
 \limsup\frac{-\log F_m(a^2)}{ma}
 \le 2(1+1/\epsilon)\eta^2+\frac{\log 16-\log q(C)}{C}.
$$
Only the two possible one-block log factors need convergence. No error is multiplied by an uncontrolled number of blocks after division by $ma$. Let $C\to\infty$ using (8), then $\eta\downarrow0$, then $\epsilon\downarrow0$. This proves the missing upper bound $\sqrt{3/2}$ on the exponent.

## 5. Matching direction from the proposal

For completeness here is a verification of the [three-axis argument of Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a788c5f59c2d778069733ddb52d86049903b7a5c/nestdelay/blocks.md).

Fix $C>0$ and a truncation degree $k$. Keep only $b=\lfloor(m-1)/l\rfloor$ full blocks of length $l=\lfloor C/a\rfloor$ in both folded lists. Within each block and each list subtract the mean prefix. This decreases the word sum as one applies the orthogonal projection killing the constant vector separately to every index of the array of word outputs. It removes the previous spins exactly. Truncate to total degree at most $k$ per block, again decreasing the sum. The remaining operator on the matrix Hilbert space is $H_z^{\otimes b}$ with identity on unused spins. Here $H_z\ge I$ is the **uncompressed** one-block centered word form with this truncation, unrelated to the matrix $H$ in (5). Tensor factorization follows by shuffling the commuting letters. For invariant trials the same bound holds with the lowering axis changed simultaneously to $x$ or $y$ across all blocks.

Define $A\#_t B=A^{1/2}(A^{-1/2}BA^{-1/2})^t A^{1/2}$ and $\mathcal M(A,B,D)=(A\#_{1/2}B)\#_{1/3}D$. This mean lies below the arithmetic mean by the scalar power inequality after congruence. It respects tensor powers and inversion by its formula. It is monotone by the positive integral representation of the binary mean with integrand $(A^{-1}+sB^{-1})^{-1}s^{t-1}\sin(\pi t)/\pi$ on $s>0$ (diagonalize after congruence). Thus the average of the three tensor powers dominates the tensor power of their mean. Relaxing (1) to all matrices with this smaller denominator gives
$$
 F_m(a^2)\le
 \langle I_l,\mathcal M(H_x^{-1},H_y^{-1},H_z^{-1}) I_l\rangle^b ,
$$
where $I_l$ denotes the identity matrix of unit normalized Hilbert–Schmidt norm.

For clarity the one-block limit uses bounded inverse operators. With $B^0=B-\int_0^1 B(u)\,du$ and $E_k(v)=\sum_{p=0}^k v^p/p!$, the symbol of $H_n$ is $h_n=E_k(C^2 Z_n(B^0))$ by the site expansion of Section 3. Here the two lists both contribute, giving the factor $1/2$ in $Z_n$. More precisely, on any fixed polynomial vector in the scaled spin components, all inner products involving a fixed number of these forms converge to the corresponding Gaussian inner products by expanding the words, including all averaged indices. To approximate $H_n^{-1}p_l$ for a polynomial vector $p_l$, choose a cylinder polynomial $q$ close to $p/h_n$ in Gaussian $L^4$. Such polynomials are dense by conditioning on increasing finite time grids and finite-dimensional Gaussian polynomial density. Then
$$
 \|H_n^{-1}p_l-q_l\|_2\le\|p_l-H_n q_l\|_2\ \longrightarrow\
 \|p-h_n q\|_{L^2}
$$
where convergence refers to the right side of the inequality. This last error is arbitrarily small by Hölder. Contraction therefore transfers products of these inverses successively on the identity vector to products of the reciprocal symbols, on the same Brownian path.

Add $\rho I$ to each inverse, $\rho>0$, to increase the bound. All powers and inverses in the means can now be uniformly approximated by polynomials on fixed compact positive spectral intervals, since the inputs and intermediate means lie between $\rho I$ and $(1+\rho)I$. This gives the scalar limit $\mathbb E\prod_{n=x,y,z}(h_n^{-1}+\rho)^{1/3}$. Send $\rho\downarrow0$ and then $k\to\infty$ by bounded convergence. The result is
$$
 \mathbb E e^{-(C^2/3)\int |B^0|^2}
 =\left(\frac{\sinh(C\sqrt{2/3})}{C\sqrt{2/3}}\right)^{-3/2}.
$$
Indeed the centered covariance on zero-mean functions inverts the Neumann Laplacian there, by differentiating the Brownian covariance against a zero-mean function and subtracting the output mean. Its eigenvalues are $(j\pi)^{-2}$, $j\ge1$, giving the displayed product. Since $b/(ma)\to1/C$, taking negative logs and then $C\to\infty$ gives the lower bound $\sqrt{3/2}$ on the exponent. Combined with Section 4 this proves the theorem.

The result concerns the finite full-sector projection of the question. It gives no claim about trapping in lower excitation sectors or the convergence of time evolution.
