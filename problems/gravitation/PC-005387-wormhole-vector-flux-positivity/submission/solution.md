# PC-5387 · Positive vector and tensor forms across area-constrained Einstein–Maxwell junctions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonspherical stability of area-constrained Einstein–Maxwell wormholes](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/)

**Partial result**

On the fixed-flux contour the coupled vector sector reduces to two one-forms with positive curl terms and a positive semidefinite algebraic matrix. The area and mean-curvature boundary terms generate no additional vector potential. The actual matching variables and their conjugate fluxes give cancellation of the boundary pairing, also for the dipole and for a core with several ends. The tensor sector has a positive scalar form. Neither sector contains a physical negative mode.

This is a new calculation following the withdrawn vector claim and unsuccessful static scalar analysis in #11178. It uses a real dual flux integral and explicit elimination of the vector constraints. It makes no claim about the scalar sector or about the sign of a real radial lapse variation. The argument assumes the ordinary fixed-flux saddle, without extra charged surface degrees of freedom or extra boundary kinetic terms.

## Setting and real variables

Put $n=D-2$. In every piece the metric is $g_{ab}(x)dx^a dx^b+r^2(x)\gamma_{ij}(y)dy^i dy^j$ with $g$ Riemannian on a surface $\Sigma$ and $\gamma$ the unit round metric on $S^n$. A junction is a curve in $\Sigma$ times the whole sphere. The induced line element and radius agree, while their normal derivatives can jump. In the core $r$ is constant. The derivation only needs $r>0$, the warped product form, continuity at the walls and stationarity of the full constrained action. It makes no use of a common exterior time coordinate.

Take the action $-(16\pi G)^{-1}\int R$ with its outward Gibbons–Hawking–York terms on every piece, the area multipliers at the walls and the fixed-flux Maxwell action. The latter has a useful real representation. Write $\mathcal A$ for the electric one-form, $e^2>0$ for the Maxwell coupling and $H$ for a real auxiliary $n$-form. The first-order Maxwell action is

$$\frac{e^2}{2}\int H\wedge *H+i\int d\mathcal A\wedge H-i\int_{\partial_\infty}\mathcal A\wedge H_f .\tag{1}$$

Here the last term projects onto prescribed flux, with orientation fixing its sign. Completing the square in $H$ gives $\int |d\mathcal A|^2/(2e^2)$ and the flux projection. Instead integrate the real Fourier variable $\mathcal A$. It imposes $dH=0$, equality of the two tangential pullbacks of $H$ across every internal cut, and pullback $H_f$ on the outer boundary. This follows directly by integrating $d(\mathcal A\wedge H)$ piecewise with a common tangential $\mathcal A$. The remaining action is the positive real first term of (1). Its background is $H=Q\nu$, with $\nu$ the unit sphere volume form and $Q$ a flux density, absorbing normalization and orientation. In electric variables $d\mathcal A=i e^2 *H$ at the saddle, as appropriate to imaginary electric field. This dualization retains Maxwell fluctuations. It avoids treating a real perturbation of an imaginary electric solution as an independently chosen contour. Metric-dependent Gaussian measure factors are beyond the classical Hessian considered here.

Only the normal component of a displacement of a wall is geometric, and it is a scalar on the sphere. Tangential displacements are reparametrizations. Likewise the multipliers and the base metric have no vector or tensor harmonic of the types below. There is no radial lapse or conformal factor variable in either block. We give the real physical quadratic reduction for the vector block explicitly.

## Vector harmonics and flux completeness

Take a real divergence-free unit vector harmonic $V$ normalized by $\int |V|^2\nu=1$. Its Hodge eigenvalue on one-forms is $\lambda=(\ell+1)(\ell+n-2)$ for $\ell\ge1$. Put

$$S_{ij}=\nabla_{(i}V_{j)},\qquad m=\lambda-2(n-1)=(\ell-1)(\ell+n).$$

Integration by parts using $\operatorname{Ric}(\gamma)=(n-1)\gamma$ gives $\int|S|^2\nu=m/2$. In particular $\ell=1$ is Killing. For $\ell\ge2$, a sphere diffeomorphism $\xi(x)V$ eliminates the vector-derived sphere metric perturbation proportional to $S$. This gauge can be taken on both sides in a common wall chart since the induced angular metric agrees. For $\ell=1$ that perturbation is absent. A tangential choice of identification across a wall can first be absorbed into the wall coordinates, leaving any physical relative rotation in the connection below.

Define $\beta=\iota_V\nu$ and $\alpha=\delta_\gamma\beta/\lambda$, where $\delta_\gamma$ is the sphere codifferential. Then $d_\gamma\beta=0$, $d_\gamma\alpha=\beta$, $\int|\beta|^2\nu=1$, $\int|\alpha|^2\nu=1/\lambda$. The vector block in the flux representation is parameterized by two real base one-forms $A,B$ as follows,

$$ds^2=g_{ab}dx^a dx^b+r^2\gamma_{ij}(dy^i+V^i A)(dy^j+V^j A),\qquad H=Q\nu+d(B\wedge\alpha).\tag{2}$$

At first order $A$ is the full mixed metric component divided by $r^2$. For the flux, the mixed pieces in this harmonic are a base one-form times $\beta$ and a base two-form times $\alpha$. Closure relates their coefficients to $-B$ and $dB$ exactly. Indeed the vector harmonic of an electric field with angular potential proportional to $V^\flat$ has angular factors $V^\flat,d_\gamma V^\flat$, whose angular duals are proportional to $\beta,\alpha$. Closure does not require $B$ to be exact, even on a core of positive genus. In $n=2$, $\alpha$ is a nonconstant scalar harmonic and $\beta$ its derivative. The magnetic dual interchanges sphere parity labels in that dimension. The block here is labeled by the electric vector harmonic. No flux change in the pure angular component occurs.

The quadratic completion of the metric in (2) is permissible at a stationary constrained saddle. In fact its volume element and the area element of any wall are exactly unchanged. The pullbacks match when the tangential $A$ agrees. The fixed-flux condition is exact as well. For Killing $V$ the residual gauge transformation is $A\mapsto A+d\xi$, $B\mapsto B-Qd\xi$, consistent with pulling back the background sphere volume form.

## Gravity, including the wall terms

Use form norms with the factorial included, so $|dA|^2=(dA)_{ab}(dA)^{ab}/2$. Write $h=r^2\gamma$ and let $D_a=\partial_a-\mathcal L_{A_a V}$ on fiber tensors. The second fundamental forms of the fibers up to a common sign are

$$K_{aij}=\tfrac12D_a h_{ij}=r\partial_a r\,\gamma_{ij}-r^2 A_a S_{ij},\qquad k_a=h^{ij}K_{aij}=n\partial_a\log r.$$

For clarity the submersion scalar-curvature identity in these conventions is

$$R=R_g+R_h-\tfrac14 r^2|V|^2(dA)_{ab}(dA)^{ab}-K_{aij}K^{aij}-k_a k^a-2\nabla_a k^a.\tag{3}$$

Here $k$ is basic, so the divergence shown is on the base. One way to verify (3) uses the horizontal lifts $X_a=\partial_a-A_a V$. Their vertical bracket is $-(dA)_{ab}V$. The vertical part of $\nabla_{X_a}X_b$ is half that bracket by Koszul, with squared norm $U=r^2|V|^2(dA)_{ab}(dA)^{ab}/4$ summed in an orthonormal base frame. The horizontal trace of sectional curvatures is $R_g-3U$, the vertical trace is $R_h-|k|^2+|K|^2$ by Gauss, and twice the mixed trace is $2U-2\nabla_a k^a-2|K|^2$ from the derivative of the fiber shape operator. Their sum gives (3). In particular $K$ has no cross term with its background trace because $S$ is trace-free.

The outward unit normal of a wall with base normal $N$ is $N^a X_a$. Its divergence computed using the unchanged determinant is $\nabla_a N^a+nN(\log r)$ exactly, since $V$ is divergence-free. Thus every mean-curvature term, including those on the two sides of an internal cut, is independent of $A$. The area multiplier is independent of $A$ as well. The base-divergence term of (3) is independent of $A$ even when $\partial_N r$ jumps. This checks the possible wall potential directly. Integrating over the sphere gives the gravitational quadratic coefficient

$$I_{V,g}=\frac{1}{32\pi G}\int_\Sigma \left[r^{n+2}|dA|^2+m r^n|A|^2\right]d\mu_g.$$

## Flux square and matching conditions

In the orthogonal coframe of (2), $\nu$ expressed in coordinate differentials is the new vertical volume form minus $A\wedge\beta$ in that coframe. There is no higher term because there is only one base one-form $A$ in this harmonic. Also $\iota_V\beta=0$. In $dB\wedge\alpha$ any coframe correction has three base indices and vanishes. The orthogonal components of $H$ are therefore $Q$ times the vertical unit-sphere volume form, $-(B+QA)\wedge\beta$, and $dB\wedge\alpha$. Their norms include the powers of $r$ for their angular indices. Subtracting the unchanged background term gives

$$I_{V,H}=\frac{e^2}{2}\int_\Sigma\left[\frac{r^{4-n}}{\lambda}|dB|^2+r^{2-n}|B+QA|^2\right]d\mu_g.$$

Orthogonality of the sphere harmonics diagonalizes these expressions in the harmonic label. Equivalently the quadratic horizontal metric term uses the norm of the linear curl, the mixed flux term the norm of the sum of linear contractions, and the pure angular part is unchanged for arbitrary connections. Thus the single-mode computation polarizes to the full block.

Set $C=(A,B)^t$ and write the sum as

$$I_V=\tfrac12\int_\Sigma\big[( *dC)^t D( *dC)+\langle C,M C\rangle_g\big]d\mu_g,$$

$$D=\operatorname{diag}\left(\frac{r^{n+2}}{16\pi G},\frac{e^2r^{4-n}}{\lambda}\right),\quad M=\begin{pmatrix}m r^n/(16\pi G)&0\\0&0\end{pmatrix}+e^2 r^{2-n}\binom{Q}{1}(Q,1).\tag{4}$$

The Hodge star here is on the oriented base. The form has $D>0$, $M>0$ for $\ell\ge2$ and $M\ge0$ of rank one for $\ell=1$.

In a common orientation, let $t$ be a common unit tangent to the wall. The **trace data** are continuity of $A_t$ by the induced metric, and of $B_t$ by the pullback of $H$. The boundary variation on a piece is $\int_{\partial\Sigma}\delta C^t D *dC$ with the induced orientation. Thus the **momentum data** are continuity of $P=D*dC$ in the common orientation, since the induced orientations are opposite. The second entry implements the Maxwell condition complementary to closure. In electric terms the component of $*H$ along $d_\gamma V^\flat$ is proportional to $r^{4-n}*dB/\lambda$ by $\alpha=\delta_\gamma\beta/\lambda$. The mixed electric tangential condition follows on shell from the tangential derivative of this coefficient and the Maxwell equation. The first entry is the mixed metric momentum. There is no Robin term added by hand. The pairing $\int C^t P$ cancels across every cut, with no even/odd ansatz, for arbitrary radii and temperatures allowed by the saddle. If sphere charts are glued by a fixed isometry the trace and momentum vectors are rotated by the same orthogonal transformation in harmonic space.

At an outer cutoff fixing the induced metric and the electric flux pullback sets the varying $A_t,B_t$ to zero. The alternative of fixing a vanishing electric angular potential gives zero second momentum instead, also with zero pairing. The usual decaying form domain at infinity is obtained by removing the cutoff, or by closure of the zero-source form. No growing source at infinity is included.

## Reduction of the physical vector variables and the dipole

There is a direct way to see the sign after the constraints, including the role of the shift. In a collar with a radial coordinate, the components normal to the circle have no radial derivatives in (4). In a first-order Gaussian representation introduce a real scalar pair $Y$ conjugate to the two curls, replacing the curl term in the action by

$$\tfrac12\int Y^t D^{-1}Y\,d\mu_g+i\int Y^t dC.$$

Integrating $Y$ restores (4). Integrating by parts in $C$ imposes equality of the two $Y$ traces at every cut by the common tangential $C$ integration. Equivalently work on the entire joined base with continuous $Y$ and no internal boundary. The outer term vanishes for fixed zero tangential source. For $\ell\ge2$ integration of the algebraic one-form pair now gives the physical two-scalar action

$$\tfrac12\int\left[Y^t D^{-1}Y+\langle dY,M^{-1}dY\rangle_g\right]d\mu_g.\tag{5}$$

Indeed the source of $C$ is imaginary and proportional to $*dY$, and completing its square produces the positive derivative term. In particular integration of the normal components enforces the vector constraints with positive Schur complement. This exhibits the physical contour without making an assumption about a scalar lapse. Equivalently one can first minimize the positive form (4) in its auxiliary normal components for prescribed tangential data. The scalar transmission conditions from (5) are continuity of $Y$ and cancellation of the outward fluxes $M^{-1}\partial_N Y$. If using an on-shell real momentum variable $P$ in place of the Fourier variable, the same trace rule follows from $M C$ proportional to $*dP$ and continuity of $C_t$. These are generally coupled conditions in a basis that diagonalizes an exterior potential.

For $\ell=1$ the null direction of $M$ is $v=(1,-Q)^t$. After quotienting the exact gauge shifts along $v$, integration of the remaining massless connection against its curl source imposes $d(v^tY)=0$. This is the angular Gauss law. For example in variables $A$ and $B+QA$ the coefficient of $dA$ in the Fourier coupling is $Y_1-QY_2$ and that of $d(B+QA)$ is $Y_2$. Thus $Y_1-QY_2$ is a single constant on the connected base, transmitted through all cuts. The action becomes

$$\tfrac12\int\left[Y^tD^{-1}Y+\frac{|dY_2|^2}{e^2 r^{2-n}}\right]d\mu_g,\qquad Y_1=QY_2+\text{constant}.$$

The varying scalar has continuous trace and cancelling outward derivative fluxes with the displayed weight. The residual constant, if allowed to vary, enters a nonnegative square. A fixed angular ensemble can remove it. Flat rotational connections may give global zero directions on a multiply connected base. They cannot lower the action. The original trace and momentum conditions also apply in this case in a common gauge. This separate reduction avoids division by the vanishing dipole mass.

## Tensor harmonics

For $n\ge3$ take a transverse traceless sphere harmonic $T$ of unit norm, $-\nabla^2 T=k_T^2T$, $k_T^2=\ell(\ell+n-1)-2$, $\ell\ge2$. There is no independent Maxwell tensor harmonic. Vary the fiber metric along $h=r^2\gamma\exp(2\psi T)$ using one raised index in the exponential. Both determinants at fixed base and on each wall are unchanged. The mean-curvature trace and the norm of $Q\nu$ are unchanged as well. In (3) the new trace-free shape term gives $|d\psi|^2$ after the sphere integral. For the fiber curvature, the linearization of $\operatorname{Ric}-(n-1)\gamma$ on TT tensors of the unit sphere is $(-\nabla^2+2)/2$, by commuting derivatives in the Ricci variation. The first variation of integrated curvature on a fixed-volume path contracts minus the Ricci tensor with the variation. Subtracting $(n-1)$ times the varying metric is harmless by the determinant constraint. With tangent $2\psi T$ the second derivative is thus $-2(k_T^2+2)\psi^2$ at unit radius. The action coefficient is

$$I_T=\frac1{16\pi G}\int_\Sigma r^n\left[|d\psi|^2+\frac{\ell(\ell+n-1)}{r^2}\psi^2\right]d\mu_g.$$

Continuity of $\psi$ and cancellation of $r^n\partial_N\psi$ from the two sides follow from the induced metric and variation. The boundary pairing vanishes exactly. On $S^2$ there is no such independent tensor sector.

These nonnegative forms rule out negative spectrum on the physical zero-source vector and tensor domains, including arbitrary base dependence and the multiple-boundary core. The scalar sector contains normal displacements, base metric variables and the contour issues absent from this proof. Nothing here uses or restores the proposed static scalar negative direction of the earlier submission.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/)

- [PC-5387](https://openrsi.foundation/openrsi-physics/commons/p/PC-005387/) and [Di Ubaldo, Iliesiu and Maskalaniec](https://arxiv.org/abs/2611.33415), sections 3–4 and appendix E for the saddles, constraints and the scalar contour issue.
- Earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178), [junction review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8160780669) and [contour review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8194950693). The vector argument was withdrawn there. No conclusion of that submission is assumed here.
- [Hawking and Ross](https://arxiv.org/abs/hep-th/9504019) for electric charge projection and magnetic duality. [Kodama and Ishibashi](https://arxiv.org/abs/hep-th/0308128) for the charged harmonic sectors. The junction calculation below works before diagonalizing into exterior master fields.

## Prior work on this problem

My earlier [#11178](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178) was not accepted. Its vector argument was withdrawn and its proposed scalar direction did not establish a physical negative mode. Here a different reduction derives the vector action, wall and Maxwell conditions, dipole Gauss law and tensor action without assuming a sign for the scalar sector. No scalar claim is resubmitted.
