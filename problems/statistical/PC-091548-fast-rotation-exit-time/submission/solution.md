# PC-91548 · A uniform positive uphill time excess through the fast-rotation diffusion scaling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a biased active Brownian particle always take longer on average to exit uphill?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/)

**Partial result**

For every finite F,A>0 I prove strict uphill delay simultaneously for 0<f≤F and 0<U≤A√ν once ν is sufficiently large. The leading asymptotic is explicit with relative error O(ν^(-1/2)) uniform even for vanishing f or U. It includes propulsion growing at any fixed multiple of √ν. A boundary identity eliminates the unknown half-cylinder response from the leading coefficient.

Partial solution. The threshold for ν is not numerical. The unrestricted question at arbitrary parameters remains open. The means are under the original law.

## 1. Result

Fix any finite positive $F,A$. Put
$$
 \epsilon=\nu^{-1/2},\qquad a=\epsilon U,\qquad
 r=a^2/2,\quad D=1+r,\quad B=7r^2/8,\quad
 H(s)=\sqrt{s}\coth\sqrt{s},\quad H(0)=1 .
$$

**Theorem.** Uniformly for $0<f\le F$ and $0<a\le A$ as $\epsilon\downarrow0$,
$$
 m_- - m_+
 =\frac{\epsilon^2 f r}{D^2}
 \left[ H'(s)+\frac{7r}{4D}(1-H'(s))+O_{F,A}(\epsilon)\right],
 \qquad s=\frac{f^2}{4D^2}.                                      \tag{1}
$$
In particular the excess is positive throughout this region for sufficiently large $\nu$. Indeed $0<H'(s)\le1/3$ for $s\ge0$, by differentiating
$H(s)=1+2\sum_{n\ge1}s/(s+\pi^2n^2)$, as in [the supplied note, §2](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md). The positive lower bound on $[0,F^2/4]$ also makes the error relative $O_{F,A}(\epsilon)$.

For fixed $f,U$ this gives $f U^2 H'(f^2/4)/(2\nu^2)$ as the leading term. The proposal gives the quadratic coefficient at $U=0$ for fixed $\nu$. Its error bound there does not give (1), where even nonzero fixed $a$ is allowed. At leading order the effective drift-diffusion process would give equal directional times. Both a fourth-order bulk correction and the absorbing walls matter for the first difference.

We work with the unweighted exit law of [Tasinkevych, Le and Ryabov](https://arxiv.org/abs/2609.27425). In particular the angular average is taken before normalizing by the exit probability.

## 2. Interior solutions

Write $C=a\cos\theta$, $L=-\partial_\theta^2$, $\langle g\rangle$ for normalized circular mean and $P g=g-\langle g\rangle$. Products in angular averages below are bilinear. For exit at sign $\sigma$ use $F_\sigma(q)=\mathbb E[e^{-qT}{\bf1}_{X_T=\sigma}]$. As in the supplied note, $F_\sigma$ is the mean at $x=0$ of the solution of
$$
 u_{xx}+(f-C/\epsilon)u_x-\epsilon^{-2}Lu-qu=0,\quad -1<x<1,          \tag{2}
$$
with boundary value one at $\sigma$ and zero at $-\sigma$. This follows by stopping for $q\ge0$. At fixed parameters the exit time has an exponential tail by bounded drift and the translational Brownian noise. Thus
$$
 m_- - m_+=\left.\partial_q\log(F_+(q)/F_-(q))\right|_{q=0}.
$$

Let $\Lambda(t),\phi(t)$ be the eigenvalue and eigenfunction of $-L-t C$ issuing from $0,1$, normalized by $\langle\phi\rangle=1$. They are analytic for small complex $t$, uniformly for $a$ in compact sets. This follows by solving the projected equation on mean-zero functions with $L^{-1}$ and using the mean equation for $\Lambda$ (the derivative of this system in the unknowns is invertible at $t=0$). The expansions in angular $H^2$ and in scalars are
$$
 \phi(t)=1-t C+t^2 R+O(t^3),\qquad R=(C^2-r)/4,\qquad
 \Lambda(t)=r t^2-B t^4+O(t^6).
$$
In fact $LC=C$, $LR=C^2-r$, the cubic eigenfunction coefficient solves $L\phi_3=r C-C R$, and $-\langle C\phi_3\rangle=-r^2+\langle C^2 R\rangle=-7r^2/8$. The eigenvalue is even by a half-turn in angle.

Exact interior solutions are $e^{\lambda x}\phi(\epsilon\lambda)$ for either bounded root of
$$
 0=\lambda^2+f\lambda-q+\epsilon^{-2}\Lambda(\epsilon\lambda)
  =D\lambda^2+f\lambda-q-\epsilon^2 B\lambda^4+O(\epsilon^4).       \tag{3}
$$
Throughout, we allow $q$ in a small complex disc about zero and $f,a$ in small complex neighborhoods of the real compact parameter sets, including zero. On a sufficiently large fixed circle in $\lambda$ the quadratic strictly dominates the perturbation, and there are exactly two roots inside, counted with multiplicity. Write their sum $S=\lambda_++\lambda_-$ and half-difference $w=(\lambda_+-\lambda_-)/2$. With $\lambda_\pm^0$ denoting the quadratic roots,
$$
 S=-f/D+\epsilon^2 (B/D)
 \frac{(\lambda_+^0)^4-(\lambda_-^0)^4}{\lambda_+^0-\lambda_-^0}
 +O(\epsilon^4),\qquad
 w^2=f^2/(4D^2)+q/D+O(\epsilon^2).                                 \tag{4}
$$
The quotient equals $(-f/D)(f^2/D^2+2q/D)$. Expansion at distinct roots proves (4), with uniform continuation through coincidence by the contour integral for the sum of powers of zeros using the logarithmic derivative of (3).

## 3. Decaying wall solutions with a free mean

On the half-cylinder $z\ge0$ consider
$$
 \mathcal L_{b,d}v=v_{zz}+(C-b)v_z-Lv-dv .
$$
For small complex $b,d$ there is a unique exponentially decaying solution of $\mathcal L_{b,d}v=0$ with $P v(0)=P g$ prescribed. Define the scalar functional
$$
 \mu_{b,d}(g)=\langle g\rangle-\langle v(0)\rangle .
$$
Thus the full trace of the decaying solution is $g-\mu_{b,d}(g)$. In particular $\mu_{b,d}(1)=1$.

Here are details of the inverse and uniformity used below. Work with $e^{\eta z}v$ in $H^2$ for a sufficiently small fixed $\eta>0$ and projected trace in $H^{3/2}$ on the circle. At $b=d=0$, for real $a$, solve $\mathcal L_{0,0}v=h$ by writing $v=m(z)+v_0$, $\langle v_0\rangle=0$. If $J(z)=\int_z^\infty\langle h(t)\rangle\,dt$, integration gives
$$
 m'=-\langle C v_0\rangle-J,\qquad
 v_0''+P(C v_0')-Lv_0-C\langle C v_0\rangle=P h+C J .
$$
With homogeneous Dirichlet trace, the negative of the second operator on mean-zero functions is coercive on $H^1$ before weighting. In the usual Hermitian energy, the drift has zero real part by integration by parts. The other terms control both derivatives and $|\langle C v_0\rangle|^2$. The angular spectral gap controls the $L^2$ norm. The coercive form gives the inverse, and the equation then gives $H^2$ control by the Dirichlet Laplacian estimate (sine transform in $z$ and Fourier series in angle). The bounds are uniform on the real compact set. Nonzero trace can be lifted by extending each frequency $n\ne0$ by $e^{-|n|z}$. Conjugating the zero-trace operator by $e^{\eta z}$ changes it by $O(\eta)$ from $H^2$ to $L^2$, so the inverse persists. Integration toward infinity is bounded on weighted $L^2$ with norm at most $1/\eta$. This controls $J$ and recovers $m$ with its two derivatives. This proves the claimed isomorphism including the projected trace, with weighted $L^2$ forcing. Small complex perturbations of $a,b,d$ preserve it by a Neumann series. The maps, including $\mu$, are analytic and uniformly bounded there. The trace at $z=l\ge1$ has $H^{3/2}$ norm $O(e^{-\eta l})$ times the input norm by the translated trace estimate on a strip.

## 4. Removing the wall constants

For $d=0$ abbreviate $\mu_b=\mu_{b,0}$. The extension $u_b(g)$ with full trace $g$ obtained by adding the constant $\mu_b(g)$ to the decaying solution tends to $\mu_b(g)$ at infinity. Define $K_b g=-\partial_z u_b(g)|_{0}$, and let $J_\pi$ shift angle by $\pi$. Write
$$
 X=\mu_0(C),\qquad Y=\mu_0(R),\qquad M=\left.\partial_b\mu_b(C)\right|_0 .
$$
We need the exact identity
$$
 M+\frac{Y-X^2/2}{D}=\frac{r}{2D}-\frac{B}{D^2}.                  \tag{5}
$$

For $u$ solving $\mathcal L_{b,0}u=0$ and $v$ solving the equation with drift $-(C-b)$ the following expression is constant in $z$ by the equations and angular integration by parts,
$$
 \langle v u'-v'u+v(C-b)u\rangle .
$$
Use $u=u_b(g)$ and first $v=1$. Evaluation at zero and infinity gives
$$
 \langle K_b g\rangle=\langle(C-b)g\rangle+b\mu_b(g).
$$
Now take $g=C$ and $v=J_\pi u_{-b}(J_\pi C)$, also with trace $C$. Its limiting constant is $-\mu_{-b}(C)$. The same evaluation gives
$$
 -\langle C K_b C\rangle+\langle C K_{-b} C\rangle-br
       = b\mu_b(C)\mu_{-b}(C).
$$
Therefore $2\langle C K'_0 C\rangle=-r-X^2$ where the prime on $K$ denotes differentiation in $b$.

For a second identity take $k>0$ small, $b=k+\Lambda(k)/k=Dk-Bk^3+O(k^5)$ and $v=e^{-kz}\phi(-k)$. This solves the opposite-drift equation and decays. The constant flux vanishes. Hence
$$
 \langle\phi(-k) K_b g\rangle=\langle(k+C-b)\phi(-k)g\rangle.
$$
Subtract the identity with $v=1$, divide by $k$ and use $\phi(-k)=1+k C+k^2 R+O(k^3)$. This yields
$$
 D\mu_b(g)=\langle (1+C^2)g-C K_b g\rangle
 +k\langle(-r C+C R)g-R K_b g\rangle+O(k^2).
$$
At order zero with $g=R$ we have $D Y=\langle C^2R-C K_0 R\rangle$. The constant flux at $b=0$ with $u=u_0(C)$ and $v=J_\pi u_0(R)$ gives $\langle R K_0 C\rangle=\langle C^2R-C K_0R\rangle=D Y$, using $J_\pi R=R$ and $J_\pi C=-C$. At first order with $g=C$ we therefore get
$$
 D M=-\langle C K'_0 C\rangle+(-r^2+\langle C^2R\rangle-D Y)/D
     =(r+X^2)/2-B/D-Y .
$$
This proves (5) for real $a$, hence also in the small complex neighborhoods by analyticity.

## 5. Matching the two walls

At the right wall take $z=(1-x)/\epsilon$. At the left take $z=(1+x)/\epsilon$ and shift the angular coordinate by $\pi$. The respective equations are the half-cylinder equations with $b=\sigma\epsilon f$ and $d=\epsilon^2 q$. In these coordinates the scalar boundary response of each interior solution at $\sigma=\pm1$ is
$$
 E_\sigma(\lambda)=e^{\sigma\lambda}
    \mu_{\sigma\epsilon f,\epsilon^2 q}\big(\phi(\sigma\epsilon\lambda)\big).
$$
Put $\ell=1-\epsilon X$, $G(\lambda)=(Y-X^2/2)\lambda^2-f M\lambda$. From the expansions and the exact identity $\mu_{b,d}(1)=1$,
$$
 E_\sigma(\lambda)=e^{\sigma\ell\lambda}
                       (1+\epsilon^2 G(\lambda)+O(\epsilon^3)).    \tag{6}
$$
This is uniform for bounded $\lambda$, including its first derivative by analyticity.

To justify matching, add to a linear combination of the two interior solutions one decaying layer from each wall. At each wall prescribe the projected trace of its layer to cancel the nonconstant part of the interior trace and the opposite layer's trace. These two projected-trace equations are invertible by a Neumann series on the pair of $H^{3/2}$ spaces since the cross maps have norm $O(e^{-2\eta/\epsilon})$. Applying the local functional $\mu_{b,d}$ to the remaining boundary condition kills the local decaying trace. As the target values are constants the two scalar equations have rows $E_\sigma$ up to $O(e^{-2\eta/\epsilon})$. At the center, the angular mean of each interior solution is one and layer contributions are $O(e^{-\eta/\epsilon})$. All estimates apply to unit coefficients in a regular basis.

More explicitly, for coincident or nearby roots use the average of the two columns and their divided difference by $\lambda_+-\lambda_-$. Both extend to coincidence, by the derivative there, and depend analytically on the symmetric root data. At coincidence the derivative is still a solution by the double zero of (3). Equivalently one can integrate each analytic column against $(z-\lambda_+)^{-1}(z-\lambda_-)^{-1}$ on the fixed enclosing circle to obtain the divided difference. The projected-trace correction is linear, so these same bounds apply after correction. The limiting scalar matrix in this basis has determinant up to sign $\sinh(2w_0)/w_0$, where $w_0^2=s+q/D$. This is nonzero uniformly on the real compact set at $q=0$, and hence on small complex neighborhoods. This proves invertibility and gives an exact solution to (2). For real parameters and $q\ge0$ it is the stopped transform by uniqueness. The resulting analytic functions also justify the derivative at $q=0$.

Inverting the two scalar equations gives, up to exponentially small error,
$$
 \frac{F_+}{F_-}
 =\frac{E_-(\lambda_-)-E_-(\lambda_+)}
        {E_+(\lambda_+)-E_+(\lambda_-)} .
$$
Both differences are understood after division by the same root separation. The leading divided differences are nonzero since $\sinh(w_0)/w_0$ is positive for real nonnegative $w_0$ and the neighborhoods may be shrunk. Taking logarithms in (6) gives
$$
 \log(F_+/F_-)
 =-\ell S-\epsilon^2\big(G(\lambda_+)-G(\lambda_-)\big)
          \coth(\ell w)+O(\epsilon^3)
 =-\ell S+2\epsilon^2 f
       \left(M+\frac{Y-X^2/2}{D}\right)H(s+q/D)+O(\epsilon^3).
$$
The apparent singularity at $w=0$ is removable because the polynomial difference contains $2w$. Here $X,Y,M$ depend only on $a$. All errors are analytic in $q$ on a common disc. By (4), $\partial_q S=-2\epsilon^2 B f/D^3+O(\epsilon^4)$. Differentiate and use (5) to get
$$
 m_- - m_+=\epsilon^2 f
 \left\{\frac{2B}{D^3}
     +\left(\frac r{D^2}-\frac{2B}{D^3}\right)H'(s)\right\}
 +O_{F,A}(\epsilon^3).
$$

Finally the remainder is analytic with this uniform bound in fixed complex neighborhoods of both $a$ and $f$. The excess is odd in $f$ by spatial reflection combined with a half-turn, even in $a$ by a half-turn, and zero at $a=0$ by the passive formula. The displayed leading term has the same properties. Cauchy estimates, or division on smaller discs by the vanishing factors, bound the remainder by $O_{F,A}(\epsilon^3 |f|\,|a|^2)$ on the real compact sets. This also works where both parameters approach zero, by successive division. Substitution of $B=7r^2/8$ proves (1).

## 6. Independent checks and scope

The script solves an eight-mode cosine truncation using 44-digit decimal arithmetic. It transfers the ODE over a small interval by a Taylor series. If $L_0,R_0$ map left and right endpoint data to the center, the maps for a doubled interval are obtained by solving with matrix $I-L_0R_0-R_0L_0$ and right sides $L_0^2,R_0^2$. This follows by imposing the same relation at each half-interval center. The script evaluates a symmetric transform difference quotient, independently of the half-cylinder identities. At $\nu=1048576$ the scaled excesses for $(f,a)=(1,0.5),(2,2),(6,5)$ agree with the respective limiting predictions to relative errors below $0.0014$. Truncation, differentiation and rounding errors in this check are not certified. The analytic result uses none of its output.

The theorem does not establish strict ordering for arbitrary finite parameters, for unbounded bias or for $U/\sqrt\nu\to\infty$. It gives no stochastic ordering of the full time distributions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652)

[Zhang and Cui, supplied note §§1–3,9](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md) for the backward transform, the weak-propulsion formula and earlier regimes. [Tasinkevych, Le and Ryabov](https://arxiv.org/abs/2609.27425) for the physical model and path reweighting. [Basu et al.](https://arxiv.org/abs/1908.10624) for related free-displacement context.
