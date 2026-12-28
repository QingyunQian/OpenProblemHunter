# Anisotropic localizers for one equal-mass shell path

For Q = u·u/1.7² + w·w/10² use the real ellipsoid Q < 1. The energy bounds below are unchanged. At displacement iη with |η| ≤ h the real part loses at most (h/1.7)², within the contour budget in the proof. The graph identity applies to Q unchanged. On the real shell path u = 0 and |w|² ≤ 10, so Re Q ≤ 0.1 + o(1) throughout by compactness. This is strictly below 1/4. The imaginary width is again a/8.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9193#issuecomment-8106675403) suggested the quadratic comparison. Local physical s + i0 analyticity is already available from [Appendix A.2](https://arxiv.org/abs/2310.12199).

Here is a quantitative example for the connected four-current amplitude. The gain is for a **single FBI inversion centered at fixed kinematics**. It comes from exploiting the long spacelike directions of the threshold region. This does not assert optimality over arbitrary chains of overlapping Gaussian constructions.

## Channel and real domain

Use the equal mass $`2\to2`$ channel of [Sec. 3.1 of the source](https://arxiv.org/pdf/2502.13021), in four dimensions. Set the particle mass to one. Take the usual unbroken odd scalar sector with the one-particle pole removed from the current, the next odd threshold at three and the connected even threshold at two, with no lighter bound state in either channel. Assume tempered reduced distributions and local commutativity. Use the source's **all-outgoing** convention, stated before Eq. (1.2). With the mostly-plus metric the momentum transform has kernel $`e^{-i\sum p_i\cdot x_i}`$. At physical kinematics $`p_1^0,p_2^0<0`$ for the initial particles and $`p_3^0,p_4^0>0`$ for the final particles. On $`\sum p_i=0`$ the variables

```math
S=p_1+p_2,\quad T=p_1+p_3,\quad U=p_1+p_4
```

preserve the Euclidean control norm (the inverse is half a signed sum in each row). At the real center $`P_*`$ use

```math
(S,T,U)=((-3,\mathbf0),(0,r(\mathbf e-\mathbf n)),(0,r(\mathbf e+\mathbf n))),
 \quad r=\sqrt5/2,\quad |\mathbf e|=|\mathbf n|=1,\quad \mathbf e\cdot\mathbf n=1/2 .
```

Write $`P-P_*=(u,w)`$ grouping the three energy and nine spatial displacements. Take $`R=\{\Phi<1\}`$ on the real slice with

```math
\Phi(P)=\left(\frac{u\cdot u}{1.7^2}\right)^2+
         \left(\frac{w\cdot w}{10^2}\right)^2 . \tag{1}
```

The dots here are Euclidean bilinear, without conjugation on complexification. This polynomial equals one on the boundary. Everywhere on the real region, the $`T,U`$ energies have modulus below $`1.7<2`$, each leg energy has modulus below $`1.5+1.7\sqrt3/2<3`$, and $`S^0<0`$. Thus all the causal representations obtained by subtracting forbidden two-group cuts agree there. In particular the real coincidence bounds are independent of the spatial norm. We keep the potentially open $`S`$-channel cut.

In a vacuum product with the group $`A`$ on the left, translating that group by $`y`$ contributes $`e^{ik\cdot y}`$ for an intermediate physical momentum $`k\in K`$, where $`K`$ is the closed future cone. Thus the Fourier transform requires $`\sum_{i\in A}p_i=k`$. The odd thresholds exclude singletons and complements, and the crossed even thresholds exclude the $`T,U`$ pairs and their complements. Since $`S^0<0`$, the pair $`\{1,2\}`$ cannot be on the left. The only remaining candidate is $`A=\{3,4\}`$, carrying $`-S`$, just as in Eqs. (3.7)–(3.12).

Here and below the support argument is for the connected reduction, excluding vacuum disconnected terms. For a proper nonempty set $`A`$ other than $`\{3,4\}`$, the representation subtracting a future group $`A`$ has position support in

```math
L_A=\bigcup_{i\in A,\ j\notin A}\{x:x_j-x_i\in K\}.
```

Indeed the subtracted product is spectrally forbidden here, and time ordering factorizes when no such causal edge exists. This is the construction of Eqs. (3.3)–(3.10) in the source. The common support is contained in

```math
L=\{x:x_1=x_2,\ x_3=x_4,\ x_3-x_1\in K\}.
```

Use representatives $`\sum x_i=0`$ and orthonormal dual coordinates $`X`$, including the time sign flips, so $`P\cdot X=\sum p_i\cdot x_i`$ is the Fourier pairing. We take inverse kernel $`e^{-iP\cdot X}`$.

## A quantitative support lemma

If the Euclidean distances to all $`L_A`$ are at most $`\epsilon`$, draw $`i\to j`$ whenever $`\operatorname{dist}(x_j-x_i,K)\le\sqrt2\epsilon`$. Every one of the above cuts has an exiting edge. Therefore the set reachable from either incoming vertex is all four vertices. The two outgoing vertices reach each other. This follows because a proper nonempty reachable set has no exiting edge, so can only be $`\{3,4\}`$. Paths can be taken of length at most three, so each implied causal difference is within $`3\sqrt2\epsilon`$ of $`K`$. For differences within each pair the reverse holds too. Since the squared distances to $`K`$ and $`-K`$ sum to the squared Euclidean norm, each pair separation is at most $`6\epsilon`$. The outgoing minus incoming pair mean is within $`3\sqrt2\epsilon`$ of $`K`$ by convexity. Projecting onto coincident pairs and then onto the allowed mean difference therefore gives

```math
\operatorname{dist}(X,L)^2\le(36+18)\epsilon^2 .
```

In particular at distance at least $`|X|/16`$ from $`L`$ some representation has support at distance greater than $`|X|/128`$.

## Deformation including the boundary term

Use a smooth cutoff $`\chi`$ supported inside $`R`$, equal to one through $`\Phi=0.8`$, as allowed for distributions in [Sec. 3.2](https://arxiv.org/pdf/2502.13021). For common real boundary value $`G`$ take the FBI transform

```math
F_\tau(X)=\int \frac{d^{12}k}{(2\pi)^{12}}
 e^{ik\cdot X-\tau\Phi(k)}\chi(k)G(k).
```

It is the convolution of the position distribution of **any** chosen representation with the transform of the cutoff kernel. This lets us move the momentum contour in the kernel alone. The same bounds below hold with polynomial factors in $`k`$.

Put $`a=1/20000`$. For $`0\le\tau\le a|X|`$ and $`\operatorname{dist}(X,L)\ge|X|/16`$ we claim a bound by a polynomial in $`1+|X|`$ times $`e^{-0.39\tau}`$. To prove it use the separated representation just found. For $`Y`$ in a fixed-width neighborhood of its support, $`Z=X-Y`$ satisfies $`|Z|\ge |X|/160`$ at large $`|X|`$. Split the kernel integral into $`\Phi\le0.8`$ and the remaining collar. The latter is bounded by a constant times $`e^{-0.8\tau}`$. Translate the inner contour by $`i h Z/|Z|`$, $`h=0.01`$, retaining the swept boundary. Along the translation

```math
\operatorname{Re}\Phi(k+i\eta)\ge\Phi(k)-6(h/1.7)^2
 \qquad (|\eta|\le h).
```

This follows by expanding both squared quadratic forms, using the real bound on each normalized squared radius. The swept side therefore costs at most $`O(e^{-0.79\tau})`$, since the Fourier factor there has modulus at most one. On the translated cap the exponent is bounded by $`-h|Z|+6(h/1.7)^2\tau<-0.79\tau`$ for $`\tau>0`$. All integration sets have bounded volume. These estimates also apply to any fixed number of $`Z`$ derivatives by inserting powers of $`k`$ before deforming.

The **unsplit** smooth compact kernel has, separately, bounds $`C_N(1+\tau)^N(1+|Z|)^{-N}`$ by integration by parts, with harmless additional polynomial factors for derivatives. Taking geometric means preserves $`e^{-0.39\tau}`$ and arbitrary polynomial decay in $`Z`$. This suffices for a tempered distribution in $`Y`$ since $`1+|Y|\le(1+|X|)(1+|Z|)`$. One may multiply by a smooth cutoff equal to one near its support and zero outside the fixed-width neighborhood. This proves the claim including the effect of the real boundary. Without separation the unsplit bound gives polynomial growth.

## Inversion and the certified complex domain

Let $`\tau(X)=a|X|`$ outside the angular neighborhood $`\operatorname{dist}(X,L)<|X|/8`$ and zero within $`|X|/16`$, interpolating with bounded derivative, and smoothing at the origin. A Lipschitz graph suffices. Use

```math
D(k,P)=\int_0^1\nabla\Phi(P+t(k-P))\,dt .
```

The inverse is the $`X`$ integral of the transform with integrand multiplied by

```math
e^{-iP\cdot X+\tau(X)\Phi(P)}
 \left(1+iD(k,P)\cdot\nabla\tau(X)\right). \tag{2}
```

Indeed for the combined exponential $`B=e^{i(k-P)\cdot X-\tau(\Phi(k)-\Phi(P))}`$ one has $`\partial_\tau B=\operatorname{div}_X(iD B)`$ at fixed $`\tau`$. The graph term in (2) follows by integrating this identity. To justify homotopy from zero for real $`P`$ with $`\Phi(P)<1/4`$, test on a compact smooth function of $`P`$. On the vertical boundary at large $`|X|`$ where $`\tau`$ is turned on, integration by parts in $`P`$ gives arbitrary inverse powers of $`|X|`$, with polynomial losses in $`\tau`$ absorbed by $`e^{-(0.39-1/4)\tau}`$. Thus the boundary disappears, and Fourier inversion at zero recovers $`\chi G=G`$ there. The same integration by parts gives the distribution boundary value from inside the following tube.

Write $`q=\operatorname{Im}P`$, $`\eta=-q_S^0`$. A sufficient open domain is

```math
\boxed{\quad\operatorname{Re}\Phi(P)<1/4,\quad
 \eta>0,\quad |\mathbf q_S|<\eta/8,\quad
 |q|<\min(2\eta,a/8).\quad} \tag{3}
```

Indeed on $`L`$ the imaginary Fourier exponent $`q\cdot X`$ is bounded above by $`-7\eta |X|/(8\sqrt2)`$. This uses $`x_3-x_1`$ future and $`|X|=|x_3-x_1|`$ there. Within distance $`|X|/8`$ it is still less than $`-\eta |X|/4`$ by $`|q|<2\eta`$. This controls the graph transition because any nonzero $`\tau`$ there has the separated estimate. Elsewhere $`\tau=a|X|`$, and $`0.39-1/4>1/8`$ gives exponential decay. The bounds are locally uniform with all polynomial insertions, proving holomorphy.

## Comparison and exact shell restriction

For the centered Gaussian $`\Phi_G=(P-P_*)^2/1.7^2`$ with Euclidean bilinear square, the identical contour proof gives (3) with $`\Phi_G`$ in place of $`\Phi`$. Its certified region is contained in (3), since $`\operatorname{Re}\Phi_G<1/4`$ and the stated bound on $`q`$ imply $`|\Phi|\le(1/4+2|q|^2/1.7^2)^2<1/4`$.

The improvement reaches beyond **even the largest admissible centered threshold ball** in this norm. Its radius cannot exceed $`\sqrt{4+|\mathbf T_*|^2}=\sqrt{21}/2`$, by varying $`T^0`$ alone to the two-particle threshold. Take the following exact shell family:

```math
S=(-3-i\eta,\mathbf0),\quad
 T=(0,r_\eta(\mathbf e-\mathbf n')), \quad
 U=(0,r_\eta(\mathbf e+\mathbf n')), \qquad
 r_\eta=\sqrt{(3+i\eta)^2/4-1}.
```

Choose the root near $`r`$ and rotate the real unit vector $`\mathbf n'`$ continuously from $`\mathbf n`$ to $`-\mathbf n`$. The four inverse legs have $`p_i^2=-1`$ and conserve momentum. The final pair has $`p_3+p_4=-S=(3+i\eta,\mathbf0)`$. Its Fourier factor on $`L`$ has modulus $`\exp[-\eta(x_3^0-x_1^0)]`$, while $`s=-S^2=(3+i\eta)^2`$ gives $`\operatorname{Im}s=6\eta>0`$ as in (3.12). For small positive $`\eta`$ the imaginary norm divided by $`\eta`$ tends to $`\sqrt{1+4(3/(4r))^2}=\sqrt{2.8}<2`$. The limiting spatial displacement squared is at most $`8r^2=10`$, attained at the far endpoint. Hence $`\operatorname{Re}\Phi\le0.01+o(1)`$ throughout. At the far endpoint **every** such centered ball Gaussian has limiting real localizer at least $`10/(21/4)=40/21>1`$, outside its boundary-damping certificate. The quartic continuation includes open relative shell neighborhoods along the path and their physical boundary values. More generally its restriction consists of the usual on-shell quadrics intersected with (3) on the component under consideration. This is a gain in the stated inversion certificate. It does not represent a physical obstruction to extending the amplitude by other means.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
