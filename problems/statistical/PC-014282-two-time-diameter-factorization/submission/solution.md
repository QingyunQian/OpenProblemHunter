# PC-14282 · An all-order, two-snapshot criterion for continuum charge–current factorization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic charge–current factorization after interacting continuum quenches](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

**Full solution**

Under stated fixed-time clustering at separated current cuts, I characterize the desired order-by-order factorization by a signed first spatial moment of connected density words at times 0 and T. A sufficient test uses permutation invariance only on bounded ballistic windows and tightness of a signed diameter tail. It requires no velocity cutoff. I verify the conditions in a continuum gas of independently moving bound molecules with interacting constituents.

The question asks for conditions. This is a conditional equivalence and sufficient criterion, not a claim that initial clustering alone suffices. The explicit example has confining interactions within molecules, with no forces between different molecules. I make no assertion of the large-time criterion for a finite-coupling Lieb–Liniger quench.

## A criterion in terms of charge measurements at two times

Take current positive to the right. All equalities of generating series below are coefficientwise. They require finite ordered moments of the specified products, with a common regularization if needed. Convergence at a fixed nonzero counting field is unnecessary.

I give conditions for the limit in the question, including a necessary and sufficient test under fixed-time clustering. The test uses density counts on bounded cells at two times, without exponentiating currents or imposing a light cone.

### Fixed-time assumptions and the two ends

Write $A=Q_{[0,R]}(0)$, $B=Q_{[0,R]}(T)$ and let $J_0,J_R$ be currents integrated up to $T$ at the two cuts. Assume conservation $B=A+J_0-J_R$ and homogeneous, reflection-covariant dynamics and state. Use the ordinary connected expectation $\kappa(X_1,\ldots,X_n)$ defined by the set-partition moment formula with the original order kept in each block. At **fixed** $T$, assume for every ordered word in $A,J_0,J_R$ containing a current that

* connected expectations with $J_0$ but no $J_R$ have a finite limit as $R\to\infty$,
* connected expectations containing both cuts tend to zero.

This involves integrated charges, so pointwise clustering for a fixed number of local insertions alone would not justify it. For example, absolute integrable envelopes in all inserted density positions relative to the first cut, with pointwise decay for a receding second cut, suffice by dominated convergence. Conditional convergence in the displayed order is enough.

Let $\Delta_n(T)$ denote the coefficient of $\chi^n$ in the **first log minus the second** after the spatial limit. The common normalization cancels. The coefficient obtained by replacing $J_0$ by $J_0-J_R$ is exactly twice $\Delta_n(T)$ in that limit. Indeed, expansion of a log of an ordered product of exponentials gives the connected words with the same exponential weights. This follows by assigning a variable to each exponential, differentiating with separately labeled slots, and using the set-partition formula for derivatives of a logarithm. Terms without a current cancel. Terms with currents from both cuts disappear. Those using just $-J_R$ equal those using just $J_0$ by reflection about $R/2$, preserving slot order.

Thus it suffices to compare $e^{\chi B}$ and $e^{\chi A/2}e^{\chi(B-A)}e^{\chi A/2}$. For a binary word $w$ of length $n$ let $K_w(R,T)$ be the connected expectation with $0$ standing for $A$ and $1$ for $B$. For mixed words set
$$
 d_w=-\sum_{l=0}^{a(w)}\sum_{r=0}^{b(w)}
 \frac{(-1)^{n-|w|_1-l-r}}{2^{l+r} l!\,r!\,(n-l-r)!},
 \tag{1}
$$
where $a,b$ count leading and trailing zeros. This follows by assigning the outer slots to the two half-exponentials. Pure words have zero difference. For each given number of ones the $d_w$ sum to zero, by the scalar commuting identity. Write $w^\uparrow$ for the sorted word and $D_w=K_w-K_{w^\uparrow}$. The fixed-time assumptions imply $D_w(\infty,T)$ exists, by expanding every $B$ into $A$ and currents. We have
$$
 2\Delta_n(T)=\sum_{\text{mixed }w}d_w D_w(\infty,T). \tag{2}
$$
This keeps all partially nested products that a calculation of fully nested commutators alone would miss.

### The spatial criterion

Choose arbitrary fixed units of length and use half-open cells $[j,j+1)$. For $s\ge1$ let $b_w(s,T)$ be the sum over $n$ labeled cell positions in $\{0,\ldots,s\}$, with both $0$ and $s$ represented, of their ordered connected number correlations with times $w_iT$. Subtract the corresponding sum with time word $w^\uparrow$. Coincident positions are allowed. The sorting applies to the time labels in the summed expression. It is equivalent to permuting the full slots by relabeling the dummy positions.

Define, in this order,
$$
 H_w(j,T)=\lim_{M\to\infty}\sum_{s=j}^M b_w(s,T),\qquad
 L_w(T)=\lim_{m\to\infty}\sum_{j=1}^m H_w(j,T).
$$
Both limits exist under the fixed-time assumptions. The necessary and sufficient condition for the question is, for each $n\ge3$,
$$
 \boxed{\quad \sum_{w\ {\rm mixed}} d_w L_w(T)=o(T).\quad} \tag{3}
$$
In particular the test involves the **diameter**, with no multipoint current estimates at growing times. When absolutely summable with a first moment, $L_w=\sum_{s\ge1}s b_w(s,T)$. The ordered definition above also works when that rearrangement would be invalid.

To prove this, set $D_w(0,T)=0$. By translation invariance the number of translates of a labeled configuration of diameter $s$ inside $m$ cells is $(m-s)_+$. Hence
$$
 b_w(s,T)=D_w(s+1,T)-2D_w(s,T)+D_w(s-1,T).
$$
The diameter-zero term is linear in $m$ and disappears. Since $D_w(m,T)$ converges at fixed $T$, telescoping gives $H_w(j,T)=D_w(j-1,T)-D_w(j,T)$ and $L_w=-D_w(\infty,T)$. This proves (3) by (2). The two exponentials agree through second order by direct multiplication.

A useful sufficient version separates hydrodynamic scales from the tails.

1. For each fixed $a>0$, connected two-time charge words on $[0,\lfloor aT\rfloor)$ divided by $T$ agree to $o(1)$ under slot permutation. For example this holds if their ballistic limits are cumulants of classical transported charges.
2. For each mixed word,
$$
 \lim_{a\to\infty}\limsup_{T\to\infty}
 T^{-1}\left|\sum_{j>\lfloor aT\rfloor} H_w(j,T)\right|=0. \tag{4}
$$
An alternative stronger sufficient tail bound is $\sum_{s>aT} s |b_w(s,T)|=o_a(1)T$ uniformly at large $T$.

Split the outer sum at $\lfloor aT\rfloor$. The first piece divided by $T$ tends to zero by the telescoping identity and condition 1. The second is controlled by (4). This argument never exchanges the two limits required in the question.

### An interacting continuum example with unbounded velocities

Here is a solvable class illustrating both the meaning and the limitations of these hypotheses. Consider a Maxwell–Boltzmann gas of bound pairs on the line. The two constituents of each pair interact through a harmonic potential of their separation. Different molecules are independent. For each molecule use center and relative variables $X,r$ and Hamiltonian
$$
 P^2/(2M)+p_r^2/(2\mu)+\mu\omega^2 r^2/2.
$$
Both constituents count towards particle number, at $X\pm r/2$ for equal masses. Quench the spring frequency between positive values. The center packet and initial relative state can be even Gaussians. Place independent translates of this two-body state at Poisson center labels of intensity $\lambda>0$. This is the thermodynamic marked-particle state, obtainable by first limiting the label region to a finite box. It is homogeneous and reflection invariant. Connected equal-time density correlations between separated cells have Gaussian decay since a single pair must contribute to all of them. The free center has unbounded velocities and no exponential propagation cone. Number and current operators for different molecules commute. The integrated current per molecule at a cut is the change of the count on its right, by the continuity equation for the constituent positions.

For sums of one-molecule operators $Y_i$, every ordered connected expectation is
$$
 \lambda\int_{\mathbb R}\langle Y_1(y)\cdots Y_n(y)\rangle_{\rm pair}\,dy,
$$
where $y$ translates the initial center. Indeed the expectation of a product of exponentials first factors over molecules and the Poisson generating functional turns its logarithm into the integral of the one-pair expectation minus one. This does not require a Wick expansion within a molecule.

For fixed time, subtract in each snapshot word the scalar $2^n1_{[0,R]}(y)$ from the one-pair integrand. Its absolute value is bounded by
$$
 C_n\sum_{b\in\{0,R\}}\left(1+\frac{|y-b|}{1+T}\right)^{-2}. \tag{5}
$$
To see this, telescope the product against its scalar values, replacing the rightmost factor first. All remaining operators have bounded norm. The norm of a wrong-side projection on the original state is bounded by the square root of its tail probability. The fourth centered moments of constituent displacements are $O((1+T)^4)$ by free center motion and bounded oscillator motion. This proves (5). For words with currents the scalar current is zero and the same bound holds. Split the integral at $R/2$ and use coordinates relative to the nearer end. At either end the other end's current tends strongly to zero, since a translated spectral half-line projection tends strongly to zero or identity at both times. Dominated convergence proves both fixed-time assumptions.

Finally scale $y=Tu$. On the original pair space the initial positions divided by $T$ tend to $u$ and the final positions to $u+P/M$. More precisely the Weyl unitaries converge strongly by the linear oscillator and free-center formulas, hence so do interval projections at continuity points of the limiting spectral measures. The initial scalar only excludes finitely many $u$ and the momentum spectrum has no atoms. The limiting operators commute. For fixed $R=\lfloor aT\rfloor$ in this scaling, (5) gives an integrable majorant in $u$ uniform for large $T$. Therefore the divided word differences vanish. For the spatial limit taken first, use the two endpoint integrals obtained above, each with half-line projections. The same scaling gives an integrable bound $C_n(1+|u|)^{-2}$ at each end and again commuting limits. Hence $D_w(\infty,T)/T\to0$. Subtracting the finite ballistic-window result and telescoping proves (4). This verifies factorization at every order for this quench with binding forces.

The criterion itself has no molecular assumption. Verifying its large-time hypotheses in a gas with collisions between all particles is a separate dynamical problem. Strong initial clustering alone has not been used as a substitute for them.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

[Official PC-014282](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/714.json) · [Horváth, Doyon and Ruggiero, §4.2 and Appendix B](https://arxiv.org/pdf/2507.05954) · [Earlier solution #8712](https://github.com/OpenRSI-Foundation/physics-commons/issues/8712) · [Ballistic fluctuation context](https://arxiv.org/abs/2411.14406)

## Prior work on this problem

Horváth, Doyon and Ruggiero study the factorization and nested commutators. Kuang, Commons #8712, gives an all-order estimate in a paired impenetrable gas using free fermions, plus a cubic criterion for general interactions. The present result treats every word and order using two-time cell counts, with a prescribed summation for oscillatory tails. The interacting molecular example uses no fermionization.
