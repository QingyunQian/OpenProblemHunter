# PC-90195 · Short controlled trajectories of a random binary incidence operator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All entropy in this note is in bits. The proof uses the full local records to bound their number by entropy subadditivity, but only the much smaller alphabet of pairs of messages on one edge is used for a method-of-types sum.

## 1. Statement

Fix a field $\mathbb F_q$ of characteristic two, a degree $d$, and positive local dimensions

$$
0<r_R\le r_L<d/2.
$$

Each side of a bipartite graph has $n$ vertices with $d$ labeled sockets each. Match the $dn$ left sockets uniformly to the $dn$ right sockets. A vertex $v$ on side $s$ carries a matrix $F_v$ with $r_s$ rows and $d$ columns $f_{vj}$. Every such matrix is fixed before the matching and may vary with the vertex. On each side assume a fixed distribution of bases of socket columns, possibly depending on $F_v$, giving each socket inclusion probability $r_s/d$. For example, partition the sockets into $d/r_s$ disjoint bases and choose a uniform part. Assume also that every nonzero $z$ has $|F_v^{\mathsf T}z|\ge3$. The symmetric operator $A$ has, per matched pair $(v,j),(w,k)$, block $f_{vj} f_{wk}^{\mathsf T}$ from $w$ to $v$ and its transpose in reverse. Multiple edges contribute by addition.

Consider a trajectory

$$
y_0=x_0,\qquad y_{t+1}=A y_t+x_{t+1}\quad(0\le t<h),\qquad A y_h=0.
\tag{1}
$$

The $x_t$ are arbitrary controls, including controls chosen after seeing the graph. Fix any $\alpha>0$ and any $\beta<1/2$. Suppose $h\le\beta\log_q n$. At every time $t$ assume on each side the number of vertices with nonzero $x_t$ is at most $n p_t$, where $0\le p_t\le1/2$. Put

$$
\mathcal B=\sum_{t=0}^{h}
\big[H_2(p_t)+p_t r_L\log_2 q\big].
$$

**Lemma.** There are constants $\epsilon_0,c>0$ depending only on the fixed parameters such that with probability at least $1-2^{-cn}$ there is no trajectory (1) with $\mathcal B\le\epsilon_0$ and some state $y_i$, $0\le i\le h$, supported on at least $\alpha n$ vertices. The bound holds simultaneously over lengths and control profiles.

For example $p_t=n^{-\delta}$ at every step works for any fixed $\delta>0$. Exponentially decreasing bounds $p_t\le\epsilon b^{-t}$ with fixed $b>1$ also work for sufficiently small $\epsilon$, as do their reversals. Merely bounding total space-time weight by $\epsilon n$ allows a term of order $\epsilon\log h$ for the location in time. The lemma as stated does not charge that case a fixed budget.

## 2. Messages and counting

At socket $j$ of vertex $v$ write as outgoing message the length-$(h+1)$ word of scalars $f_{vj}^{\mathsf T} y_t(v)$. Its incoming message is the word at the other socket. In the local equations, $F_v$ times the vector of incoming symbols at time $t$ equals $y_{t+1}(v)+x_{t+1}(v)$ for $t<h$, and is zero for $t=h$. Thus all incoming words and the control record determine the states, by forward recursion including the specified initial state. Conversely, the states, controls and incoming words at nonbasis sockets determine the basis inputs at every time, **including the last**, by solving an invertible local system. The last zero equation is essential.

Classify any joint assignment by the empirical distribution $\pi$ of the ordered pair $(a,b)$ of left and right outgoing words on a matched edge. At a left socket the ordered pair is therefore (outgoing, incoming), while at a right socket the order is reversed. There are at most $(dn+1)^{q^{2(h+1)}}=2^{o(n)}$ types. For two fixed side records of this type, the probability that a uniform matching joins only equal ordered pairs is

$$
\frac{\prod_{a,b}(dn\,\pi(a,b))!}{(dn)!}
\le 2^{-dnH(a,b)+o(n)}
$$

uniformly, by the factorial estimate with error $O(q^{2(h+1)}\log n)$. Count each side's assignments separately subject to its own local requirements, its type and its per-time control counts. There are only $(n+1)^{2(h+1)}$ count profiles at a fixed length, so it suffices to use the actual counts and take their larger fraction on the two sides as $p_t$.

For one side take a uniform assignment among the admissible local records of that type and profile. Let $V$ be an independent uniformly chosen vertex, $J$ an independent uniformly chosen socket of that vertex, $Y$ its state record, $X$ its control record and $B_1,\ldots,B_d$ its incoming words on the left. Its outgoing words are $A_1,\ldots,A_d$. On the left $(A_J,B_J)$ has law $\pi$. Define

$$
H_L=H(Y,X,B_1,\dots,B_d\mid V).
$$

Subadditivity bounds the logarithm of the number of left assignments by $n H_L$. This step needs no enumeration of node types. Use $H_R$ for the corresponding entropy on the right. The control entropy $H(X\mid V)$ on either side is at most $\mathcal B$ by subadditivity in time and the zero versus nonzero split.

## 3. Nonpositive exponent

Write $I=I(a;b)$, $H_a=H(a)$ and $H_b=H(b)$. On the left draw a basis $S$ independently of the local record conditional on $V$. Since any basis of outgoing words determines $Y$,

$$
H(Y\mid V)\le
\frac{r_L}{d}\sum_j H(A_j\mid V)\le r_L H_a.
$$

The input words outside $S$ together with $Y,X$ determine the remaining inputs. With the same averaging,

$$
H(B_1,\dots,B_d\mid V,Y,X)
\le (1-r_L/d)\sum_j H(B_j\mid V,A_j)
\le(d-r_L)H(b\mid a).
$$

Accordingly define nonnegative slacks $D_L,D_R$ by

$$
\begin{aligned}
H_L&=H(X\mid V,Y)+r_L H_a+(d-r_L)H(b\mid a)-D_L,\\
H_R&=H(X_R\mid V_R,Y_R)+r_R H_b+(d-r_R)H(a\mid b)-D_R .
\end{aligned}
$$

Each slack is the sum of the two nonnegative gaps just described. In addition, forward recursion gives $H_L\le\mathcal B+dH_b$. Hence

$$
r_L(H_a-H_b)\le (d-r_L)I+D_L+\mathcal B.
$$

The exponent per vertex in the union bound is therefore at most

$$
\begin{aligned}
H_L+H_R-dH(a,b)
&\le 2\mathcal B +(r_L-r_R)(H_a-H_b)
 -(d-r_L-r_R)I-D_L-D_R\\
&\le 3\mathcal B
-\frac{r_R}{r_L}D_L-D_R-r_R(d/r_L-2)I .
\end{aligned}
\tag{2}
$$

All three negative coefficients are strictly negative even when the left and right dimensions differ.

## 4. A strict gap from the first positive-density time

We prove that along any sequence of feasible types and side assignments with $\mathcal B\to0$ and the asserted positive-density state, $D_L+D_R+I$ is bounded away from zero. This implies uniform constants in the lemma by contradiction using (2).

Let $p(t)$ be the larger of the two nonzero fractions of outgoing socket symbols at time $t$. It is determined by the type. Initially $p(0)\le p_0$, and $p(t+1)\le d p(t)+p_{t+1}$ since any newly active vertex needs an incoming nonzero symbol or a control. At a positive-density time $p(h)\ge 3\alpha/(2d)$. Choose $0<\eta<\min(3\alpha/(2d),1/(4d))$. At the first $t$ with $p(t)\ge\eta$, for sufficiently small control budget,

$$
\eta\le p(t)\le 1/3.
$$

Choose a side receiving this nonzero fraction, say the left after passing to a subsequence. The argument for the right is identical.

Suppose $D_L+D_R+I\to0$. The input part of the left slack contains $(d-r_L) I(B_J;V,J\mid A_J)$ by the final conditional entropy inequality. Together with $I=I(B_J;A_J)$ this implies $I(B_J;V,J,A_J)\to0$. For a sampled basis $S$, the difference

$$
\mathbb E_{V,S}
\left[
\sum_{j\notin S} H(B_j\mid V=v)
-H((B_j)_{j\notin S}\mid V=v,Y,X)
\right]
\tag{3}
$$

also tends to zero. Indeed the same difference with the first entropies conditioned additionally on $A_j$ is part of the slack, and their increase is at most $d I(B_J;A_J\mid V,J)=o(1)$. All expressions inside the average (3) are nonnegative.

Concretely, the vanishing of $I(B_J;V,J)$ says that the average divergence of the individual word marginals at fixed $v,j$ from the common marginal of $b$ tends to zero. The expression in (3) is the average divergence of the joint law of nonbasis inputs and $(Y,X)$ from the product of their individual input marginals and the law of $(Y,X)$. By Pinsker's inequality and marginalization, one may select $v,S$ with every individual input symbol at the chosen time tending in distribution to the same law $\mu$, and the nonbasis symbols asymptotically independent of one another and of $(Y,X)$. Here $d$ is fixed. Passing to subsequences on the finite field gives $\mu(0)\in[2/3,1-\eta]$. One can equivalently condition on the finitely many possible local matrices and bases when passing to the limit.

Choose a pivot $i\in S$. At time $t$, local inversion expresses its input symbol as a fixed linear combination of the nonbasis input symbols plus a function of $(Y,X)$, using zero for the terminal target if $t=h$. The row of $F_{v,S}^{-1} F_v$ for this pivot has a one at $i$, zeros at the other pivots, and total weight at least three. Thus there are at least two nonzero coefficients on the nonbasis inputs. Pass to a subsequence fixing the row coefficients and the law of the single-symbol offset in the limit. The pivot marginal $\mu$ is now the convolution of at least two independent, nontrivial, nonzero scalar multiples of $\mu$ and an independent offset.

Each scaled law has unique largest atom at zero with mass $\mu(0)>1/2$. Convolution of the first two has strictly smaller largest atom, since the second is supported at two or more points and the maximum of the first is unique. Further independent summands cannot increase the maximum. This contradicts the required pivot marginal. The strict entropy gap follows. Summing over the subexponential number of types, lengths and profiles proves the lemma.

## 5. Scope of the sampling assumption

Arbitrary nonzero column scalings fixed before the matching are allowed. The proof does not automatically cover weights chosen adversarially after the matching. The field size in the type count is that of a single transmitted symbol. Extra fixed block coordinates can instead be handled one scalar trajectory at a time when they decouple. The following repair argument allows a constant field extension for spectral separation without changing the base in the trajectory length $h$.

## 6. A quantitative gap independent of the scalar alphabet

Here is an explicit version of Section 4. Use $\eta<\min(3\alpha/(2d),1/(4d))$ as there and require $\mathcal B$ small enough that $\max p_t<\min(\eta,1/12)$. On the receiving side call the slack $D$ and the local dimension $r$. Write

$$
\zeta=I+\frac{D}{d-r}.
$$

Then $I(B_J;V,J,A_J)\le\zeta$ and (3) is at most $D+d\zeta$. For given $v,S$ compare the joint law of $(Y,X)$ and the nonbasis inputs to the product of the law of $(Y,X)$ with independent copies of the **common** input law. The expected divergence is at most $D+2d\zeta$, by adding the divergences from the individual marginals to the common marginal. Passing to the selected symbol of a pivot, the expected total variation error of the corresponding independent-sum model is at most $\sqrt{D+2d\zeta}$ by Pinsker and Jensen. The actual pivot law differs from the common marginal in expected total variation by at most $\sqrt{d\zeta}$ even if the pivot index is selected from the sampled basis by an arbitrary fixed rule. These estimates use base-two divergence and the loose bound $\mathrm{TV}\le\sqrt{\mathrm{KL}}$.

Let $p\in[\eta,1/3]$ be the common nonzero fraction at the selected time. The maximum atom of a sum of two independent nonzero scalings of this marginal is at most $(1-p)^2+p^2$. Indeed the probability is bounded by the product of the two $\ell_2$ norms, and the sum of squares of the nonzero masses is at most $p^2$. Additional independent summands only decrease this bound. Comparing the actual and predicted pivot masses at zero gives

$$
\eta/3\ \le\ p(1-2p)
\ \le\ \sqrt{D+2d\zeta}+\sqrt{d\zeta}
\ \le\ 2\sqrt{(1+2d)(D+I)} .
$$

Thus $D+I\ge\eta^2/[36(1+2d)]$. Up to the positive prefactors in (2) this is a strict gap depending only on $d,r_L,r_R,\alpha$. The field size enters the admissible control budget and the type count, not this gap. One may choose $\epsilon_0$ so that three times the budget is less than half the resulting exponent gap.

## 7. Spectral repair at logarithmically many vertices

Use the identical random matching, with the added assumptions $r_L>r_R$ and that the right local row codes contain no nonzero constant word. Suppose also that every nonzero vector killed by the map from right to left has support at least $\alpha n$ on the right, as guaranteed by the small-set lossless expansion in the application. Write $H$ for the rectangular matrix from left to right. Let $\Theta$ be any fixed finite Frobenius-stable set in the algebraic closure, containing zero. The following assertions hold with probability tending to one, intersected with the stated small-set expansion event.

**Full row rank.** Count assignments of a single word $y_R$ with $H^{\mathsf T}y_R=0$ and send zero on the left. Use one scalar per socket. The same basis inversion bound on each side holds, with zero right-hand side in the local equations and no control budget. In the first line of (2) one has $H_a=0$, so the exponent is at most $-(r_L-r_R)H_b$. An active vertex on the right has at least three nonzero outgoing symbols, and no active vertex sends a constant tuple. Thus the maximum probability of any one symbol is at most $1-\alpha/d$. This lower bounds $H_b$ by $-\log_2(1-\alpha/d)>0$. There are only polynomially many types, proving the assertion.

**Small Gram nullities.** For each $\theta\in\Theta$ work over the fixed finite field containing both the socket field and $\theta$. Count pairs

$$
z_L=H^{\mathsf T}y_R,\qquad H z_L=\theta y_R .
$$

The outgoing socket messages are the evaluations of $z_L$ on the left and $y_R$ on the right. As in Section 3, a local output and all input symbols off a basis determine the remaining inputs, even at $\theta=0$. The left state is determined by its incoming symbols. The right state need not be determined by its inputs, and (2) only uses forward determination on the left. Thus the exponent is nonpositive. The number of edge types and the factorial correction factors are polynomial in $n$ since the alphabet is fixed and only one symbol is transmitted in each direction. Hence the expected number of solution pairs is at most $n^{O(1)}$. Markov's inequality gives

$$
\dim\ker(HH^{\mathsf T}+\theta I)=O(\log n)
$$

with probability tending to one, simultaneously over the fixed set $\Theta$. Ranks are unchanged on passing to the algebraic closure.

**Repair.** For a fixed such $H$, let $G_\theta=HH^{\mathsf T}+\theta I$ and $k_\theta=\dim\ker G_\theta$. As $H$ has full row rank, there are $k_\theta$ columns $h_j$ of $H$ whose scalar products with the kernel restrict to a basis of the dual of that kernel. Denote their indices by $T_\theta$ and take $T=\bigcup_\theta T_\theta$, of size $O(\log n)$. In variables $t_j$ for $j\in T$,

$$
D_\theta(t)=\det\left(G_\theta+\sum_{j\in T}t_j h_j h_j^{\mathsf T}\right)
$$

is nonzero and affine in each variable. For nonvanishing set the other variables to zero and change basis by congruence so that the first $k_\theta$ basis vectors span the kernel. The unperturbed form is zero there and nonsingular on the remaining block. The coefficient of $\prod_{j\in T_\theta}t_j$ is the determinant of that nonsingular block times the square of the determinant of the selected dual evaluations, up to a nonzero basis factor. Multiaffinity follows from the rank-one updates.

Choose a fixed finite extension $E$ of the original finite field with $|E|-1>|\Theta|$. On each selected column allow a nonzero scaling $s_j\in E^\times$, so that $t_j=s_j^2+1$ ranges over $|E|-1$ distinct values. Interpolation on that grid gives choices making the product of the $D_\theta$ nonzero, since its individual degrees are at most $|\Theta|$. The interpolation is valid over the algebraic closure even if $\theta\notin E$. The repaired matrix $\widetilde H$ has nonsingular Gram matrix avoiding $\Theta$. The adjacency has semisimple zero and no nonzero eigenvalue $\lambda$ with $\lambda^2\in\Theta$. Scaling the left coordinates is a local change of row basis of the port matrices, so it preserves the port row codes over $E$.

**Transfer of the trajectory bound.** Relative to any fixed basis of $E$ over the original field, the unmodified adjacency acts independently on each scalar component. The difference between repaired and original adjacencies has output supported on at most $(d+1)|T|$ vertices, irrespective of the input. A trajectory for the repaired operator gives component trajectories for the original operator with additional controls on these vertices, also in the terminal equation. To use (1) literally, append one step with a control supported there to obtain terminal state zero. The strict-gap argument uses a positive-density time anywhere in the trajectory, so it applies with the preceding dense state in place of the last one. At least one scalar component of a dense state has at least the original support divided by $[E:\mathbb F_q]$. The extra budget is $O(h\log^2 n/n)=o(1)$, and a fixed number of added steps can be absorbed by taking the length coefficient slightly smaller than $1/2$. The trajectory event on the original matching was uniform over all small controls, so dependence of the repair on the matching is harmless.

For a binary base one may take $E$ in a tower of quadratic extensions and represent its elements by symmetric binary matrices respecting multiplication and transpose. At one step over a field $K$ choose $b$ for which $x^2+x+b$ is irreducible, choose $c^2=b$, and represent the generating root by $\left(\begin{smallmatrix}0&c\\c&1\end{smallmatrix}\right)$. Such $b$ exists because the map $x\mapsto x^2+x$ on $K$ has a two-element kernel. Iterating the representation works since all represented field elements commute. In this representation the binary operator is the underlying linear operator over $E$ restricted to binary scalars. Its spectrum over the algebraic closure is the union of the spectra of the conjugate field matrices (the finite extension is separable). A Frobenius-stable forbidden set stays excluded. In particular the construction can take $\Theta=\{0\}\cup\{\lambda^2:\lambda\in\Sigma_C\}$ for any fixed Frobenius-stable set $\Sigma_C$ of nonzero eigenvalues of the third axis.

## 8. Low entropy of whole control records

The same exclusion holds with the following more flexible hypotheses. A positive-density state may occur at **any** time. The terminal equation is still required. At a given length impose one of $2^{o(n)}$ predeclared classes of controls, allowing arbitrary controls in those classes even after the matching. For each side and class require that for every distribution on admissible assignments the control word $X$ at a uniform independent vertex $V$ satisfies

$$
H(X\mid V)\le \epsilon_0 ,
$$

and that at every time fewer than $\min(\eta,1/12)n$ vertices on either side are controlled. Here $\eta$ and the budget $\epsilon_0$ can be taken as in Section 6. The classes may include both time-length and count profiles. It suffices to impose independent side conditions containing all proposed trajectories.

Indeed the control entropy enters (2) only as a bound for the whole record. The symbol count bound is needed at the first positive-density time in Section 4, which exists equally well if a dense state occurs earlier than the last step. The proof by basis inversion still uses the terminal equation. Adding the class choice to the type count costs $o(n)$ in the exponent. In the transfer of Section 7, arbitrary extra control records on a common set of $O(\log n)$ vertices, even a set chosen after the matching, cost at most $H_2(O(\log n/n))+O(h\log n/n)=o(1)$. Thus the extended statement applies after repair too, using a smaller fixed budget and a smaller bound for the maximum fraction of controlled vertices.

For clarity, on the binary base field consider a class in which a string of successive controls at one vertex is zero or obeys one of a specified list of monic binary recurrences of degrees $\ell_j$ on its scalar components. For the vertices assigned to the $j$th option let $p_j\le1/2$ be an upper bound on their fraction on either side. No restriction on where those vertices are located is needed. A bound for the entropy of the string, at a uniform vertex on one side, is

$$
\sum_j \left[ H_2(p_j)+r_L\ell_j p_j \right].
$$

Record membership in each class by one bit and then the initial values determining the string. When $\ell_j$ exceeds the string length, the same bound holds by recording the whole string. The bound also holds if a zero class is left implicit and the last option is an unrestricted string of length $\ell_j$. Extra isolated controls of small support can be charged separately by the original entropy bound. Over an alphabet of size $q$, the contribution from the initial values acquires a factor $\log_2 q$. Both the support fractions and the list of polynomial coefficients may range over $2^{o(n)}$ possibilities. This use of records is important when the same set of vertices is controlled at many consecutive times.
