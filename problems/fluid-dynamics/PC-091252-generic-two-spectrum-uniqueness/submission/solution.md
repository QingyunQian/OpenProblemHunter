# PC-91252 · Generic local uniqueness at arbitrary contrast for two angular spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two angular spectra of internal gravity modes determine a monotone buoyancy profile?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091252/)

**Partial result**

I prove local uniqueness on an open dense set of smooth strictly decreasing positive profiles in the $C^5$ topology. On every segment in normalized inverse travel coordinates from constant to any admissible profile, there are at most finitely many exceptional positive amplitudes. The proof gives a local stability estimate using just the two spectra. On compact classes, any remaining ambiguity is distinguished by finitely many low moments of the inverse travel map.

This is a partial answer. Local injectivity on a generic set does not preclude distant profiles with identical data or settle the exceptional points. The finite-moment statement describes possible ambiguity and uses extra data only for that separate corollary.

## 1. Results

Use the profiles $\rho>0,\ \rho'<0$ of PC-91252. Write
$$
 T=\int_0^1\sqrt{\rho(x)}\,dx,\qquad
 t(x)=T^{-1}\int_0^x\sqrt{\rho(z)}\,dz,\qquad X=t^{-1},\quad p=X'.
$$
Then $\int p=1$, $p>0$, $p'>0$ and $\rho(X(t))=T^2/p(t)^2$. These coordinates and their inverse are continuous for the $C^5$ topology on $\rho$ and $p$, by differentiation and strict positivity. All profiles below may be taken smooth.

**Theorem.** There is an open dense subset of the admissible profiles in the relative $C^5$ topology such that each member has a neighborhood on which the two labeled spectra determine a unique profile. More precisely, for every admissible $p$ and $T>0$, the segment
$$
                 p_e=1+e(p-1),\qquad 0<e\le1
$$
at fixed $T$ lies in this open subset except for at most finitely many values of $e$.

The proof gives local stability in §5. At arbitrary profiles the controlling linear operator has only a finite-dimensional kernel. On any compact class, equal-spectrum profiles can be distinguished by finitely many additional moments of $X$ (§6). Only this last corollary involves additional observations. Global injectivity of the original two spectra remains open.

We extend [Ma's small-contrast argument](https://github.com/yuema137/physics-commons-tasks/blob/8044f431c4098e783ba03e261f600b7adc70d0e5/results/pc-091252-two-spectra/PC-91252.txt) by retaining the large, variable principal coefficient in the two-degree difference and using compactness and analytic continuation in place of a perturbative bound on the whole remainder.

## 2. Spectral differences

Set $a=3/2$ or $5/2$, $N=n\pi$ and write $\Lambda_{a,n}=T^2\lambda_{\ell,n}$, with $\ell=a-1/2$. The Dirichlet problem in the travel variable has potential
$$
       V_a=-p''/(2p)+3(p'/p)^2/4+a^2p^2 .
$$
In particular $\lambda_{\ell,n}\sim (N/T)^2$ and $\Lambda_{a,n}=N^2+\int V_a+o(1)$. Hence $T$ and $M=\int p^2=\lim_n(\Lambda_{5/2,n}-\Lambda_{3/2,n})/4$ are given by the observations. Write $G_{a,n}(p)=(u_{a,n}^2)'$ for a real $L^2$ normalized Dirichlet mode of the transformed problem.

For two profiles use
$$
 C=X_1-X_0,\quad p_r=(1-r)p_0+r p_1,\quad
 D=\int_0^1\frac{dr}{p_r},\quad F=DC,\quad
 H_{a,n}=\int_0^1\frac{G_{a,n}(p_r)}{p_r D}\,dr .
$$
With $\Delta$ denoting profile 1 minus profile 0,
$$
 \Delta\log\Lambda_{a,n}=-2\int F H_{a,n},\qquad
 \Delta M=-2\int \frac{\bar p'}{D} F,\quad
 \bar p=(p_0+p_1)/2. \tag{1}
$$
Indeed the normalized spectra are the physical spectra at $T=1$. Along the interpolation at this scale, the fixed-$x$ logarithmic variation of density is $-2(C/p_r)'$ evaluated at the inverse travel coordinate. Simple eigenvalue differentiation followed by integration by parts with $C(0)=C(1)=0$ gives (1), as in Ma §1. The second identity follows directly by integrating $\Delta(p^2)=2\bar p C'$.

Here is the expansion used below, with $Q_a(t)=\int_0^t(V_a-\int V_a)$:
$$
 G_{a,n}=2N\sin(2Nt)-2 Q_a\cos(2Nt)
      -N^{-1} Q_a^2\sin(2Nt)+O_{C^0}(N^{-2}). \tag{2}
$$
The expansion in Ma §2 holds uniformly in a small complex neighborhood of **each** positive real $p$ in $C^5$, with analytic remainders. To detail why no small-contrast restriction enters this assertion, subtract the potential mean and use $q=V_a-\int V_a$. In a fixed bounded neighborhood $\|q\|_{C^2}$ is bounded. For all large $n$ circles about $N^2$ of fixed radius larger than twice the potential bound isolate one eigenvalue by the free resolvent and Neumann series. For finitely many smaller $n$, use simplicity at the real profile and shrink the neighborhood. The normalized square is analytic by using the bilinear integral of the square for normalization. For the higher modes this denominator stays uniformly away from zero in the following representation.

With $k^2$ the shifted eigenvalue and $k=N+O(1/N)$ solve the Volterra equation with free term $\sin(kt)$ and kernel $\sin(k(t-z))q(z)/k$ for $z<t$. The first two iterations give, with $Q=Q_a$,
$$
\begin{aligned}
 y&=\sin kt-\frac{Q}{2k}\cos kt+
 \left(\frac{q(t)+q(0)}4-\frac{Q^2}8\right)\frac{\sin kt}{k^2}+O(k^{-3}),\\
 y'&=k\cos kt+\frac Q2\sin kt+
 \left(\frac{q(0)-q(t)}4-\frac{Q^2}8\right)\frac{\cos kt}{k}+O(k^{-2}).
\end{aligned}
$$
The first iteration uses two integrations by parts of the oscillatory term with phase $k(t-2z)$. The second uses $\int_0^t qQ=Q^2/2$ and one integration by parts for its oscillatory part. Further iterations cost $O(k^{-3})$ in value and $O(k^{-2})$ in derivative by the uniform bound on the kernel. Since $Q(1)=0$, $y(1)=0$ sharpens $k$ to $N+O(N^{-3})$. Then $\int y^2=1/2+q(0)/(4N^2)+O(N^{-3})$ by integration by parts, and $2yy'/\int y^2$ gives (2). Uniformity for pairs in (1) follows by compactness of each interpolation segment.

## 3. A Fredholm operator at arbitrary contrast

Write $F=E+O$ for the symmetric and antisymmetric parts under $t\mapsto1-t$. Put $d(t)=t(1-t)$ and take as domain the Hilbert space
$$
 \mathcal X=\{E\in L^2_{\rm sym}:d E\in H^1_0\}
          \oplus H^1_{0,\rm anti},
 \qquad
 \|F\|_{\mathcal X}^2=\|(d E)'\|_2^2+\|O'\|_2^2 .
$$
By Hardy's inequality at both ends the first norm controls $\|E\|_2$ and division by $d$ maps symmetric $H^1_0$ onto the first summand. The embedding $F\mapsto d F$ into $L^2$ is compact. This feature lets the estimate avoid any unweighted derivative of the symmetric part.

For the pair $p_0,p_1$ define the operator into $\ell^2\oplus\ell^2\oplus\mathbb R$
$$
 \mathcal L F=\left(
   \left(\int F H_{3/2,n}\right)_n,
   \left(\frac N4\int F(H_{5/2,n}-H_{3/2,n})\right)_n,\
   \int \bar p' F/D\right). \tag{3}
$$
The first two rows together are an isomorphism plus a compact operator, and the third is a scalar functional. The leading map in the first row is
$$
                 O\longmapsto (2N\int O\sin(2Nt))_n .
$$
This is an isomorphism from the second summand onto $\ell^2$ by the Dirichlet sine expansion. The principal part of the second row is
$$
 F\longmapsto\left(-2N\int \phi F\cos(2Nt)\right)_n,\quad
 \phi(t)=\int_0^1\frac{1}{p_r D}
           \int_0^t\left(p_r^2-\int_0^1 p_r^2\right)dz\,dr . \tag{4}
$$
Inside the inner integral $p_r^2$ is evaluated at $z$. The coefficient $1/(p_r D)$ is evaluated at $t$.

For every increasing $p_r$, the centered primitive in (4) is strictly negative on $(0,1)$ and has simple zeros at the ends by strict increase. Thus the symmetric part $\phi_s$ has $\phi_s/d$ strictly negative and $C^1$ on the closed interval. Multiplication $E\mapsto \phi_s E$ is an isomorphism onto symmetric $H^1_0$. On this latter space the map $Y\mapsto (2N\int Y\cos(2Nt))_n$ is an isomorphism onto $\ell^2$. Indeed integration by parts takes the sine coefficients of the antisymmetric derivative, and each such derivative has integral zero and a unique primitive vanishing at both ends. The contribution of $O$ in (4) is bounded by its $H^1$ norm. This proves invertibility of the two principal rows by triangular substitution.

For compactness, the cosine multiplier in the first row and the sine multiplier remaining at order one in the second row are smooth and vanish at both endpoints by (2). Each term factors through the compact embedding $F\mapsto d F$ followed by bounded multiplication and Fourier analysis. All further terms are compact because their kernels in $L^2$ have norms $O(1/N)$ or smaller, so finite truncations converge in operator norm. These arguments give continuity in both profiles and local analyticity in parameters on analytic segments, using the uniform complex expansion in §2. In particular the operator in (3) has finite-dimensional kernel and closed range, with Fredholm index $-1$.

## 4. Analytic continuation of injectivity

Fix $b=p-1$. On the diagonal pair $p_0=p_1=1+e b$, divide rows two and three of (3) by $e$, retaining the first row. Denote the resulting family by $L(e)$. It extends real analytically across $e=0$, as do its triangular principal terms and compact remainders. Indeed the eigenfunctions at zero contrast are independent of the angular degree, and all differences in (2) vanish there. Cauchy's estimate preserves the $O(1/N)$ bounds on the divided tails on a smaller complex disk. In (4) the divided primitive uses $2b+e b^2$ after centering. At $e=0$ it still has the strict sign and simple endpoint zeros, since $b'>0$.

We recall why $L(0)$ is injective in this extended domain. The first row forces $O=0$. Put
$$
 a_0(t)=-\tfrac12(b(t)-b(1-t)),\quad A_0(t)=\int_0^t a_0,\quad
 K(t,y)=a_0(|t-y|)-a_0(t+y)
$$
for $0\le t,y\le1/2$ in the kernel. The limit of $(G_{5/2,n}-G_{3/2,n})/(4e)$ is the variation of the free normalized mode-square derivative in potential direction $2b$. The common geometric potential variation cancels. The symmetric part of $b$ gives an antisymmetric derivative and pairs to zero with $E$. For the remaining direction $-2a_0$, the folded identity of Ma §4 gives the pairing
$$
            2\int_0^1 (\mathcal T E)(t)\cos(2Nt)\,dt,\qquad
 \mathcal T E=2A_0 E-\int_0^{1/2}K(t,y)E(y)\,dy
$$
with the half-interval expression extended symmetrically. To see the folding, the variation for the opposite direction $2a_0$ is
$4\int_0^t a_0(y)[\cos(2N(t-y))-\cos(2Nt)]\,dy$
up to a sine normalization term. This follows by the first Volterra iteration since the eigenvalue variation vanishes by parity. Pair with $E$, exchange the two integrals and reflect the first cosine coefficient about the midpoint to obtain the displayed formula. This only requires $E\in L^2$.

Vanishing second row implies $\mathcal T E$ is constant. Since $K$ is symmetric with row integral $2A_0(t)$, that constant is zero. As $a_0'<0$, $K(t,y)>0$ for $t,y>0$, and the quadratic form of $\mathcal T$ on the half interval is $\tfrac12\iint K(t,y)|E(t)-E(y)|^2\,dt\,dy$. Therefore $E$ is constant. The divided third row at zero is $\int b'E$, so $E=0$.

Now $\mathcal X$ and the target are fixed Hilbert spaces. Since $L(0)$ has closed range and is injective, it is bounded below. To handle the extra scalar row let $J(e)$ be the isomorphism of the first two principal rows, including the division above, and put $B(e)=L(e)J(e)^{-1}$. Locally along the real segment this is analytic and equals the inclusion of $\ell^2\oplus\ell^2$ in the target plus a compact operator. Thus $B(e)^*B(e)$ on the real Hilbert space is the identity plus a compact real-analytic operator family. Its complexification along the real axis is holomorphic locally by power series, with the adjoint coefficients extended by the same powers. No antiholomorphic dependence is used.

By the analytic Fredholm theorem the singular points are discrete near the segment, since the family is invertible at zero. Equivalently, at any parameter one can subtract a fixed finite-rank approximation to the compact part, leaving an invertible operator by the Neumann series on a neighborhood. The remaining invertibility condition is a finite-dimensional analytic determinant. Overlapping neighborhoods propagate the non-identically-zero alternative from zero. Compactness of $[0,1]$ gives only finitely many singular points. For real $e$ invertibility of the normal operator is equivalent to a lower bound for $L(e)$.

## 5. Local stability and density

Define the regular set by the condition that the undivided operator (3) for the diagonal pair is bounded below. This is open by operator norm continuity. The segment result of §4 makes it dense by approaching $e=1$ from below on each segment.

At each regular profile, all pairs sufficiently near it have a common lower bound in (3), even if neither is the central profile. Applying (1) to the actual difference $F=D(X_1-X_0)$ gives
$$
 \|F\|_{\mathcal X}\le C\left(
 \|(\Delta\log\Lambda_{3/2,n})_n\|_{\ell^2}+
 \|(N\,\Delta\log(\Lambda_{5/2,n}/\Lambda_{3/2,n}))_n\|_{\ell^2}
 +|\Delta M|\right).
$$
All right-hand data are observed or their spectral limits. The norm on the left controls $\|X_1-X_0\|_2$ since $D$ is bounded below. Equal spectra imply identical $X$ and identical $T$, hence the original profiles coincide. This establishes the theorem without measurements along a path of perturbed profiles.

## 6. A finite-dimensional restriction on any global ambiguity

For every compact class of admissible profiles in $C^5$ there is an integer $m$ such that equality of the two spectra and of the moments $\int_0^1 t^j X(t)\,dt$, $0\le j\le m$, forces equality of profiles in the class. These moments are extra data in this corollary.

Otherwise take distinct pairs agreeing in the spectra and the first successively longer lists of moments. Pass to a convergent subsequence of pairs. Normalize $F=D(X_1-X_0)$ in $\mathcal X$ for each pair, which is possible since the spectra fix $T$. The normalized sequence has unit norm and is annihilated by its pair operator by (1). It converges weakly along a subsequence. Since $D$ converges uniformly and stays bounded below, every polynomial moment of the weak limit divided by the limiting $D$ vanishes. Polynomial density forces the weak limit to be zero. The first two rows converge in operator norm, so the limiting pair operator applied to the sequence tends to zero. Its compact part takes the weakly null sequence to zero in norm. Its principal isomorphism cannot do so for unit vectors. This contradiction proves the claim.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091252/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11214)

[Zhang and Cui, §§3 and 5](https://github.com/DelicateNorman/two-degree-buoyancy/blob/bf1f25a28c046aea74766889bc2db89cd24f947b/proof.md) for travel coordinates and the folded kernel. [#12142](https://github.com/DavetheSlayer/physics-commons-solutions/blob/4f24db03ceff01f0088ab8d12cc72df568f4ed52/pc-91252/proof.md) for the perturbative stability approach. [Ma, #12561](https://github.com/yuema137/physics-commons-tasks/blob/8044f431c4098e783ba03e261f600b7adc70d0e5/results/pc-091252-two-spectra/PC-91252.txt) for local uniqueness near constant profiles without a cone condition on the difference. I use the exact interpolation, expansion and folded first variation from this work. The analytic continuation step uses the [analytic Fredholm theorem](https://leautaud.perso.math.cnrs.fr/files/spectral-theory-2025.pdf#page=57), Theorem 5.3.1.

## Previous submissions

[Problem #11214](https://github.com/OpenRSI-Foundation/physics-commons/issues/11214) for the travel coordinates and constraints. [#12142](https://github.com/OpenRSI-Foundation/physics-commons/issues/12142) for perturbative stability and [#12561](https://github.com/OpenRSI-Foundation/physics-commons/issues/12561) for the small-contrast uniqueness and folded-kernel proof. The new step handles arbitrary contrast generically via an analytic Fredholm family.
