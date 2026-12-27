# A sharp finite-block theorem from a cubic nilpotent compression

For a half-filled sea with at most $R$ arcs let $k$ be its first nonzero positive Fourier frequency. I prove the requested finite inequality whenever
$$
 R<N\le 3k .
$$
Equality forces the regular sea up to rotation and null sets. The hypothesis only requires vanishing Fourier coefficients at $1,\ldots,\lceil N/3\rceil-1$. It does **not** require a rotational symmetry. For instance one can take a Blaschke product with a zero of order $k$ and generic remaining zeros inside the disk in the construction below. The proof also orders a continuum of determinant tests before integrating to obtain entropy.

## From arcs to a contraction

Use $s=2\mathbf1_E-1$, $\widehat s_j=\int s(\theta)e^{-ij\theta}d\theta/(2\pi)$, $F(z)=2\sum_{j>0}\widehat s_j z^j$. Its real part is the harmonic extension of $s$, because the mean is zero. Thus
$$
 B=\tan(\pi F/4)
$$
maps the disk into itself and has unimodular boundary values almost everywhere. It is a finite Blaschke product of degree at most $R$. Indeed for oriented arcs $(a_j,b_j)$ one has
$$
 e^{i\pi F/2}=\prod_j (1-ze^{-ib_j})/(1-ze^{-ia_j}),
$$
by expanding the logarithms. The Cayley transform to $B$ preserves the degree bound. A rational inner function factors by dividing out its disk zeros and applying the maximum principle to the remainder and its reciprocal. Its zero order at zero is $k$, in particular $k\le R$.

Let $J$ be the nilpotent shift on $N$ analytic coefficients and $T=B(J)$. It is the compression of isometric multiplication by $B$, a strictly lower triangular contraction. The transpose of $C_N(E)$ satisfies
$$
 \pi(C_N(E)^\top-I/2)=\arctan T+(\arctan T)^*=T+T^*=:H ,
$$
since $T^3=0$ by $3k\ge N$. The number of unit singular values of $T$ is at least $N-R$, and that of $T^2$ at least $(N-2R)_+$. To see this write $B=P/Q$ with numerator and denominator degrees at most $R$. Multiplication on polynomials $Qh$ with $\deg h<N-R$ needs no truncation. Apply the same argument to $B^2$. The regular sea gives $T$ equal to a phased $J^R$.

## The length-three part splits off

Put $l=(N-2R)_+$. Take an $l$-dimensional subspace $U$ on which $T^2$ preserves norm. Both steps are isometries there, so $T^*Tu=u$ and $T^*T^2u=Tu$ for $u\in U$. Also $T^*u=T^{*3}T^2u=0$, and $T^3u=0$. Consequently $U,TU,T^2U$ are mutually orthogonal, and their direct sum reduces $T$ to $l$ copies of the length-three shift. Call the residual compression $D$. It retains at least $p=N-R-2l$ unit singular values. Here $p\ge0$ since $N\le3R$. The regular pattern has the same $l$ triples, $p$ length-two chains and the remaining singleton sites.

## A determinant comparison for the rest

For $0<t<2/\pi$ put $Y_\pm=D(I\mp tD)^{-1}$. Since the triangular factors have determinant one,
$$
 \det(I\mp t(D+D^*))=\det(I-t^2 Y_\pm^*Y_\pm).
$$
This follows by subtracting $t^2 D^*D$ from $(I\mp tD)^*(I\mp tD)$ and taking the congruence. The left matrices are positive definite by the correlation spectrum. Therefore $t\|Y_\pm\|<1$. On this ball
$$
 \mathcal F(Y)=-\log\det(I-t^2Y^*Y)=
 \sum_{a\ge1}\frac{t^{2a}}a\|Y\|_{2a}^{2a}
$$
is strictly convex, using the Schatten norms and in particular the strictly convex squared Frobenius term. Because $D^3=0$, $Y_\pm=D\pm tD^2$. Averaging gives
$$
 -\tfrac12\log\det(I-t^2(D+D^*)^2)
 \ge\mathcal F(D)\ge -p\log(1-t^2).
$$
Both bounds are attained on the regular residual chains. Restoring the common triples gives the determinant comparison for $H$ at every $t$. It is in the required direction because
$$
 \log 2-h(1/2+x)=-\tfrac12\int_0^1\log(1-4u^2x^2)\,\frac{du}{u^2}.
$$
This scalar formula follows by expansion or differentiation. Take $t=2u/\pi$, sum and integrate.

## Rigidity and limits

Equality requires $D^2=0$ and exactly $p$ unit singular values with no other positive ones. Thus $T$ is a partial isometry of rank $N-R$. But $B(z)=z^k b(z)$ with $b(0)\ne0$ makes the rank exactly $N-k$, so $k=R$. The degree bound forces $B(z)=e^{i\gamma}z^R$ and the inverse strip map gives a rotated regular sea. Conversely this always realizes equality.

For a nonsymmetric family in the theorem take $B=z^k(z-a)/(1-\bar a z)$ with $0<|a|<1$, $k+1=R$, and take the arcs where $\Re B>0$ on the circle. The inverse strip map has zero mean at the origin and boundary real part equal to the sign, so this indeed gives half filling. The two consecutive nonzero Taylor orders of $B$ rule out any nontrivial rotational invariance of the sea. The result applies simultaneously up to $N=3(R-1)$.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) studies the unrestricted asymptotic optimum and local finite variations. The argument here is global in a constrained family at finite size. For $N>3k$ both the arctangent and the midpoint of the two resolvents acquire higher powers. The proof does not decide the general conjecture.
