# PC-7717 · An exponential obstruction to tensor-stable positivity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** The finite-power estimate below rules out every nontrivial candidate with diagonal-unitary covariance in either orientation, including the entire three-parameter generalized Choi family. It also applies to maps without symmetry. The existence question for unrestricted maps remains open.

## An inequality from a single twirl

Write $C=\sum_{ij}|i\rangle\langle j|\otimes P(|i\rangle\langle j|)$ for the unnormalized Choi matrix of a positive map $P:M_d\to M_e$. A Hermitian matrix is block positive when its quadratic form is nonnegative on every product vector. The Choi test for positivity is block positivity of $C$, by evaluating on $\bar x\otimes y$. For tensor powers we group all inputs on one side and all outputs on the other. Write $\Gamma$ for partial transpose on the output side.

Let $\Omega_r=\sum_{i=1}^r |ii\rangle$ and $\omega_r=|\Omega_r\rangle\langle\Omega_r|/r$. Take any product filter $L=A\otimes B$ from the two sides of $C^{\otimes h}$ to two copies of $\mathbb C^r$, with $r\ge2$ and $h\ge1$. Suppose
$$
 K=L C^{\otimes h} L^\dagger,\quad
 \operatorname{Tr} K>0,\qquad
 F=\frac{\operatorname{Tr}(K\omega_r)}{\operatorname{Tr}K}>\frac1r .
$$
Suppose $P^{\otimes h}$ and $P^{\otimes(hm+1)}$ are positive, with $m\ge1$. Then $F\le1$. For every unit vector $\psi=\sum_{i=1}^k s_i u_i\otimes v_i$ in Schmidt form with $k\le D=r^m$, define $S_A=\sum_i s_i |u_i\rangle\langle u_i|$, $S_B=\sum_i s_i |v_i\rangle\langle v_i|$. We have
$$
 \boxed{\quad \langle\psi|C|\psi\rangle
 +\eta_m\,\operatorname{Tr}\big[C(S_A\otimes S_B)\big]\ \ge 0,
 \qquad \eta_m=\frac{1-F^m}{(rF)^m-r^{-m}} .\quad} \tag{1}
$$
In particular, for $r^m\ge\min(d,e)$,
$$
 \lambda_{\min}(C)\ge -\eta_m\operatorname{Tr} C,
 \qquad 0\le\eta_m<(rF)^{-m}.
$$
All statements hold also with $C$ replaced throughout by $C^\Gamma$, since full transposition of each output tensor power preserves positivity.

**Proof.** A product congruence preserves block positivity. Its nonzero block-positive output always has positive trace, since a zero trace forces every diagonal in every product basis to vanish, and product projectors span the Hermitian matrices. Twirling $K/\operatorname{Tr}K$ by $U\otimes\bar U$ gives an isotropic operator. It has eigenvalue $F$ on $\Omega_r$, and the other eigenvalue is $(1-F)/(r^2-1)$. The product vector $|12\rangle$ tests this other eigenvalue, giving $F\le1$.

Apply $L$ separately to $m$ disjoint groups of $h$ copies, leaving the last copy unchanged. Apply a **single** $U\otimes\bar U$ Haar twirl in dimension $D$ to the filtered groups together. This convex average of local unitary conjugations preserves block positivity across the grouped cut. The normalized filtered part before twirling has trace one and overlap $F^m$ with $\omega_D=\omega_r^{\otimes m}$. By the isotropic twirl formula (equivalently, the commutant is spanned by $I$ and $\omega_D$), the resulting joint matrix is
$$
 (uI+v|\Omega_D\rangle\langle\Omega_D|)\otimes C,\qquad
 u=\frac{1-F^m}{D^2-1},\quad v=\frac{F^m-u}{D}>0 .
$$
Only the filtered part has been divided by $(\operatorname{Tr}K)^m$. Test on a product across the cut, using the vectors
$$
 \sum_{i=1}^k \sqrt{s_i}|i\rangle\otimes u_i,\qquad
 \sum_{i=1}^k \sqrt{s_i}|i\rangle\otimes v_i .
$$
Contraction with $\langle\Omega_D|$ gives $\psi$. The identity term gives the trace in (1). Divide by $v$ and use $u/v=\eta_m$. The trace in (1) is between zero and $\operatorname{Tr} C$ by completing the Schmidt bases and summing nonnegative product diagonals with weights at most one. Finally $(rF)^m F^m>r^{-m}$ gives the strict upper bound on $\eta_m$. This proves (1).

## A quantitative rank-two test

If $C^\Gamma$ is negative on a vector of Schmidt rank two, one can always arrange $h=1,r=2,F>1/2$. Indeed let $w$ be such a unit vector, $\xi=(|12\rangle-|21\rangle)/\sqrt2$ and choose $A,B$ with $(A^\dagger\otimes B^T)\xi=w$. In Schmidt coordinates one may absorb $\sqrt2$ times the Schmidt coefficients in $A^\dagger$ and choose $B^T$ isometric, including the sign and exchange. For $K=(A\otimes B)C(A\otimes B)^\dagger$,
$$
 0>\langle w|C^\Gamma|w\rangle
 =\langle \xi|K^\Gamma|\xi\rangle
 =\tfrac12\operatorname{Tr} K-\operatorname{Tr}(K\omega_2),
$$
since $(|\xi\rangle\langle\xi|)^\Gamma=I/2-\omega_2$. Thus $K$ is nonzero and has positive trace. If $\operatorname{Tr} C=1$ and the negative expectation equals $-\epsilon$, then $\operatorname{Tr}K\le2$ by the product-diagonal argument applied to $A^\dagger A\otimes B^\dagger B$. Consequently $2F\ge1+\epsilon$, and positivity at power $m+1$ requires
$$
 -\lambda_{\min}(C)< (1+\epsilon)^{-m},\qquad 2^m\ge\min(d,e).
$$
The strict inequality here follows from the strict bound on $\eta_m$.

For all-powers positivity such a negative rank-two witness forces $C\succeq0$. Applying the same argument with a filter on $h$ copies, and also to $C^\Gamma$, shows that for any nontrivial all-powers candidate **both** $C^{\otimes h}$ and $(C^\Gamma)^{\otimes h}$ must be nonnegative on all Schmidt-rank-two vectors for every $h$. The qualitative distillation principle underlying this consequence is due to Müller-Hermes, Reeb and Wolf. Equation (1) supplies the finite-power estimate directly.

## Diagonal-unitary covariance

Suppose $P:M_d\to M_d$ obeys $P(UXU^\dagger)=UP(X)U^\dagger$ for every diagonal unitary $U$. Independence of the diagonal phases gives
$$
 C=\sum_{ij} H_{ij}|ii\rangle\langle jj|
   +\sum_{i\ne j}p_{ij}|ij\rangle\langle ij|,
$$
where $H$ is Hermitian and all $H_{ii}$ and $p_{ij}$ are nonnegative by positivity. The partial transpose is a direct sum of scalars $H_{ii}$ and blocks
$$
 \begin{pmatrix}p_{ij}&H_{ij}\\ \overline{H_{ij}}&p_{ji}\end{pmatrix}
 \quad\text{on }\operatorname{span}\{|ij\rangle,|ji\rangle\},\quad i<j .
$$
Every negative block gives a Schmidt-rank-two witness. Therefore all powers are positive **if and only if**
$$
 H\succeq0\quad\text{or}\quad
 |H_{ij}|^2\le p_{ij}p_{ji}\ \text{ for all }i<j .
$$
These are exactly CP and complete copositivity, each sufficient at every power. Composing with output transposition handles $P(UXU^\dagger)=\bar U P(X)U^T$ as well.

## Explicit horizon for generalized Choi maps

Set $d=3$, $H_{ii}=a$, $H_{ij}=-1$ for $i\ne j$, $p_{i,i+1}=b$ and $p_{i+1,i}=c$ with cyclic indices and $a,b,c\ge0$. The criterion is $a\ge2$ or $bc\ge1$. In the remaining region assume single-copy positivity, since otherwise there is already a witness.

Restrict to the first two coordinates. Use diagonal local filters with entries $(\sqrt t,1)$ and $(1/\sqrt t,-1)$ for $t>0$. The two equal-index diagonal terms have weight $a$ each, their off-diagonal coherence is now $+1$, and the remaining two diagonal weights are $bt,c/t$. Hence
$$
 F(t)=\frac{a+1}{2a+bt+c/t},\qquad
 F_*=\sup_{t>0}F(t)=\frac{a+1}{2(a+\sqrt{bc})}>\tfrac12 .
$$
Here $F(t)\le1$ whenever the denominator is positive. A zero denominator would give a nonzero block-positive matrix with zero trace. Thus $a+\sqrt{bc}\ge1$, also by taking limits if $b$ or $c$ vanishes. Apply (1) to $\psi=\Omega_3/\sqrt3$ with $m\ge2$, for which the expectation is $a-2$ and the trace term is $a+b+c$. Taking the continuous limit in $F$ gives the following sufficient condition for **failure of positivity by copy $m+1$**:
$$
 \boxed{(2-a)\big((2F_*)^m-2^{-m}\big)>(a+b+c)(1-F_*^m).} \tag{2}
$$
It always holds for sufficiently large $m$. A strict inequality persists at finite $t$, so no singular filter is required. For example $(a,b,c)=(1999/1000,8,1/32)$ gives $F_*=2999/4998$ and exclusion by copy 52. For fixed $b,c$ with $bc<1$, the sufficient horizon grows at most logarithmically in $1/(2-a)$ as $a$ approaches 2 from below, since $2F_*$ stays bounded above one. This is an upper bound on the first failing power. No minimality is asserted.
