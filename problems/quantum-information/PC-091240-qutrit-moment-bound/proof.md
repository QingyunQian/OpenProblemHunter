# Three trits in a qutrit: an unrestricted moment bound and strict local optimality

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $a>1$ solve $a^3-a=2/9$. I obtain the unrestricted, analytic bound
$$
 p < (1+a)/3 < 0.698883 .
$$
I also certify that the displayed mutually unbiased triple of the proposal is a **strict local maximizer among all POVMs** modulo simultaneous conjugation. The global gap to that triple is less than 0.001737. These conclusions concern optimized encodings and uniform questions. They do not rule out a better strategy far from this orbit.

## 1. An inequality for the largest root

Choose an effect $A_i$ uniformly and independently from each of the three measurements and put $Y_i=A_i-\mathrm{tr}(A_i)I/3$. Then $E Y_i=0$. Set $H=\sum Y_i$, $x=\lambda_{\max}(H)$, $P=\mathrm{tr}(H^2)/2$, $Q=\mathrm{tr}(H^3)/3$. The optimized score is $(1+E x)/3$. Put $d=P-1$, $e=Q-2/9$, $z=x-a$. For a traceless Hermitian three-matrix,
$$
 x^3-Px=Q,\quad zD=ad+e,\quad D=x^2+ax+a^2-P.
$$
Here $0\le x\le2$, $3x^2/4\le P\le3$. Indeed for a single centered effect $h_i=\mathrm{tr}(Y_i^2)/2\le1/3$ by maximizing a convex function on the cube of eigenvalues, and the triangle inequality gives the upper bound for $P$. The two remaining eigenvalues give the lower bound. We have
$$
 (3a^2-1)z=ad+e+dz-(x+2a)z^2 .
$$
The last two terms satisfy
$$
 dz-(x+2a)z^2 \le -\tfrac1{10} d(e-\tfrac23 d)-\tfrac1{100}d^2-\tfrac1{10}z^2 .
$$
Substitute $e=zD-ad$ on the right. The required discriminant condition is
$$
 (1+D/10)^2\le4(x+2a-1/10)((a+2/3)/10-1/100).
$$
The base on the left is positive and $D\le x^2/4+ax+a^2$. With this replacement the right minus left is concave in $x$. Both endpoint margins are positive by rational root bracketing in verify.py.

## 2. Covariance estimate for general POVMs

Write $u_i=1/3-h_i$, $U_i=E u_i$, $U=\sum U_i$, $g_i=\mathrm{tr}(Y_i^3)/3$. The eigenvalues give $|g_i|\le2(h_i/3)^{3/2}\le2/27$ by extremizing the product at fixed sum zero and sum of squares (two roots coincide at an extremum). Independence gives $Ed=-U$, $Ee\le-2U/9$, since $g_i\le (2/27)(1-3u_i)^{3/2}\le2/27-2u_i/9$. The key estimate is
$$
                          E[d(e-2d/3)]\ge -20U/3 .
$$
Indeed $d=-\sum u_i+\sum_{i<j}b_{ij}$ with $b_{ij}=\mathrm{tr}(Y_iY_j)$. In $e$ the terms are $\sum (g_i-2/27)$, the ordered pairs $\mathrm{tr}(Y_i^2Y_j)$ and terms linear in each of the three independent centered variables. The triple terms drop out. The two one-site sums have nonnegative product. The cross of $-u_j$ with $\mathrm{tr}(Y_i^2Y_j)$ costs at most $(4/9)U_j$, since $\|Y_j\|\le2/3$ and $\mathrm{tr}(Y_i^2)\le2/3$. All other unpaired centered factors integrate to zero.

It remains to pair $b_{ij}$ with the corresponding ordered terms. For $A=A_i$, $t=\mathrm{tr}A$, $L=\mathrm{tr}(A-A^2)$, we have modulo scalar matrices
$$
 Y_i^2-Y_i/3= -(A-A^2)+\tfrac23(1-t)A .
$$
Since $E t=1$ and $6U_i=3E L+E(t-1)^2$, and $2t(1-t)_+\le3u_i$ (use $\mathrm{tr} A^2\le t^2$ for $t<1$),
$$
 E[t|t-1|]=E[(t-1)^2+2t(1-t)_+]\le 9U_i-3E L .
$$
Thus $E[L+(2/3)t|t-1|]\le6U_i$. In $b_{ij}\mathrm{tr}(Y_i^2Y_j)$ the linear part contributes $b_{ij}^2/3$. The rest costs at most $(4/9)6U_i$ in expectation, by $|b_{ij}|\le2/3$ and $\|Y_j\|\le2/3$. Each unordered pair occurs in both orders.

Put $S=\sum u_i$ and $T=\sum(2/27-g_i)$. Each $b_{ij}$ has zero conditional mean given either one of its two inputs. Consequently different pairs are orthogonal in expectation, and each pair is orthogonal to all one-site terms, giving
$$
 E d^2=E S^2+\sum_{i<j}E b_{ij}^2 .
$$
The two linear parts per pair cancel the pair portion of $(2/3) E d^2$ **exactly**. On the remaining terms, $0\le S\le1$ and $T\ge 2S/9$ imply $ST-(2/3)S^2\ge-4S/9$. Thus the total loss in $E[d(e-2d/3)]$ is bounded by
$(4/9+8/9+16/3)U=20U/3$.
The one-site estimate for $Ee$ additionally strengthens the original purity condition.

Taking expectations now yields the quantitative gap
$$
 (3a^2-1)(a-E x)\ \ge\ (a-4/9)U + E d^2/100+ E z^2/10 .
$$
In particular any improvement over the proposed triple requires $U<0.02091$ by $a-4/9>13/20$ and the root brackets. Equality in the upper bound forces all effects to be rank-one projectors by the identity for $6U_i$. Next $d=0$ forces all pairs unbiased, by conditioning on two indices. In dimension three such a triple is equivalent to the one below. Indeed dephase the second basis against the first to a Fourier matrix (three unit complex numbers summing to zero form an equilateral triangle). The cyclic phase ratios of any third-basis vector have zero sum by Fourier unbiasedness and product one. They are a permutation of the cube roots of unity. The six vectors thus obtained are exactly the two remaining chirped Fourier bases, with cross overlaps of magnitude $1/\sqrt3$. Either choice has two distinct values of $x$, precluding $z=0$ identically. Compactness gives the strict bound.

## 3. Exact second variation

Use the standard basis and the two bases with columns $3^{-1/2}\omega^{a' j^2+bj}$, $a'=0,1$, $\omega=(-1+i\sqrt3)/2$. Work with the sum of 27 largest eigenvalues before division by 81. For each string set $Y=S-I$. Here $P=1$, $Q=0$ or $1/3$, and $x=1$ or the real root $r>1$ of $r^3-r=1/3$. The top eigenspace is simple. Its projector and reduced inverse are
$$
 L=(Y^2+xY+(x^2-1)I)/(3x^2-1),\quad
 R=(2xI+Y)(I-L)/(3x^2-1).
$$
These formulas follow by factoring the cubic. Summing $L$ over strings containing an effect gives exactly $G_b=\alpha I+\beta A_b$ with $\beta>0$, the same coefficients at every site. This implies stationarity under basis rotations.

Fix the first basis. Conjugate the other two independently by exponentials of traceless skew-Hermitian matrices. For infinitesimal generators $g_i$ acting on the chosen effect $A$ of a basis, put $V_i=[g_i,A]$. The mixed second derivative $W_{ij}$ is zero across bases and otherwise the symmetrized double commutator. Differentiating the simple eigenvector equation on the orthogonal complement gives the Hessian entry
$$
 \sum_{\rm strings} \mathrm{tr}\{L(W_{ij}+V_i R V_j+V_j R V_i)\}.
$$
The supplied exact calculation uses the six off-diagonal elementary skew generators and two imaginary traceless diagonal generators per basis. In zero-based order the nonzero pivots of successive symmetric elimination have indices $0,1,2,3,6,7,8,9,10,11$, all negative. Every skipped active row vanishes exactly. This calculation uses the real representation of $\mathbb Q(r)[i\sqrt3]$, exact rational reduction modulo the cubic and rational bracketing for signs. The script also verifies the gradient identities. No numerical eigendecomposition is used.

Four null directions come from the two independent internal diagonal tori in the moving bases and two from common diagonal conjugation preserving the first. These six directions are independent since a traceless diagonal operator diagonal also in a Fourier basis vanishes. They exhaust the kernel. Restricting to a transverse slice gives strict local maximality for projective triples by Taylor expansion (equivalently use the inverse function theorem in conjugation and complementary coordinates).

## 4. Allow splitting an effect

For one POVM close to its basis write $A_b=v_bv_b^\dagger+N_b$ using its top eigenpair, $N_b\ge0$, $N_b v_b=0$. Put $N=\sum N_b$. The square matrix of columns $v_b$ has product with its adjoint $I-N$. Polar decomposition gives $v_bv_b^\dagger=\sqrt{I-N}\,P_b\sqrt{I-N}$ for a nearby orthonormal basis of projectors $P_b$. Uniformly,
$$
 A_b-P_b=N_b-\tfrac12\{N,P_b\}+O(\|N\|^2).
$$
The trace pairing with $P_b$ sums to $-\mathrm{tr}N+O(\|N\|^2)$ since the top direction is $O(\|N\|)$ from $P_b$. Apply this to all three measurements. The optimized sum is smooth nearby by the simple gaps. Taylor expansion about the nearby projective triple and continuity of the gradient show that replacing it by the original POVMs costs $\beta\sum_y\mathrm{tr}N_y+o(\sum_y\mathrm{tr}N_y)$ in score before normalization. The scalar gradient part cancels by completeness. This proves strict local maximality up to conjugation for arbitrary POVMs. It leaves the global optimum open.
