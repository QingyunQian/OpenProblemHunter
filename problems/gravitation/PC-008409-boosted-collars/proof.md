# PC-8409 · A boost-optimized lower bound and an exact Hawking family

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The bound and its inputs

Use smooth data on an oriented two-sphere with $H>|P|$, with normal toward the retained end. Use $K(X,Y)=\langle\overline\nabla_X n,Y\rangle$ for future unit normal $n$, and $\omega=K(\nu,\cdot)|_{T\Sigma}$. Reversing the convention for $K$ changes $(P,\omega)$ to $(-P,-\omega)$. The result is invariant under this change.

Write
\[
 R=\sqrt{|\Sigma|/(4\pi)},\quad \widehat\gamma=R^{-2}\gamma,\quad
 k=\min_\Sigma K_{\widehat\gamma}=R^2\min_\Sigma K_\gamma,
\]
where $K_\gamma$ denotes Gauss curvature. For a smooth real function $u$ on $\Sigma$ put
\[
 D_u=H\cosh u-P\sinh u,\qquad
 Q_u=\max_\Sigma\left(D_u+
   \sqrt{(H\sinh u-P\cosh u)^2+|\omega-du|_\gamma^2}\right),
 \qquad Q=\inf_u Q_u .
\]
**Theorem.** If $k>0$ and $R^2Q^2<4k$, the outer-area-minimizing spacetime Bartnik mass in [PC-8409](https://openrsi.foundation/openrsi-physics/commons/p/PC-008409/) satisfies
\[
 m_B\ \ge\ B:=\frac R2\left(1-\frac{R^2Q^2}{4k}\right)>0.           \tag{1}
\]
One can use any $Q_u$ in place of $Q$ when the corresponding strict condition holds. In particular the choice $u=\operatorname{arctanh}(P/H)$ gives the explicit maximum of
$\sqrt{H^2-P^2}+|\omega-d\operatorname{arctanh}(P/H)|_\gamma$.

For a **round metric** and data
\[
 H=q\cosh v,\qquad P=q\sinh v,\qquad \omega=dv,\qquad
 0<q<2/R\ \text{constant},\quad v\in C^\infty(\Sigma),             \tag{2}
\]
there is exact equality
\[
 m_B=B=\frac R2\left(1-\frac{R^2q^2}{4}\right)
   =\sqrt{\frac{|\Sigma|}{16\pi}}
       \left(1-\frac1{16\pi}\int_\Sigma(H^2-P^2)\,dA\right).
\]
Indeed $k=1$ and $D_u=q\cosh(u-v)\ge q$, with $Q_v=q$. The function $v$ may change sign or have large angular derivatives. No symmetry, maximal slice, rest frame or flow foliation is imposed on competing exteriors.

**External inequality used.** The sharp lower bound uses [OpenAI, *The spacetime Penrose inequality and enclosing area*, Theorem 7.14, with Theorem 7.2 and Definition 7.1](https://github.com/openai/math/blob/main/preprints/The-spacetime-Penrose-inequality-and-enclosing-area-September-27-2026/paper.pdf), a research preprint. The sharp conclusions rely on that theorem as stated. In particular we take competitors to be smooth connected orientable one-ended initial data complete up to the given compact boundary with DEC, $g-\delta=O_2(|x|^{-a})$, $K=O_1(|x|^{-1-a})$ for some $a>1/2$, integrable $\mu,|J|$ and finite ADM limits. These are its three-dimensional asymptotic hypotheses. The theorem gives invariant ADM mass at least $\sqrt{A_{\rm enc}/(16\pi)}$ for smooth weakly future outer trapped boundary, where $A_{\rm enc}$ counts the full area of enclosing cuts. It needs neither zero ADM momentum nor an outermost condition. Section 5 also gives a positive universal multiple of $B$ independently of this sharp input under the falloff of Allen et al.

## 1. A static spacetime for the collar

Fix an arbitrary admissible exterior. Pick $u$ and a number $s$ such that
\[
                Q_u<s<2\sqrt{k}/R.
\]
Define $h=R(1-R^2s^2/(4k))$ and $f(r)=k(1-h/r)$. On $h<r\le R$ use the Lorentz metric
\[
        - f(r)\,dt^2+\frac{dr^2}{f(r)}+r^2\widehat\gamma.          \tag{3}
\]
This is a convenient DEC model even for nonconstant Gauss curvature $\widehat K$. In the static orthonormal frame the Einstein tensor has covariant entries
\[
                      (d,-d,0,0),\qquad d=(\widehat K-k)/r^2\ge0.
\]
For example the two-dimensional base Ricci term of the warped product is $-f''g_{\rm base}/2$, corrected by $-2\operatorname{Hess}r/r=-f'g_{\rm base}/r$. The angular Ricci tensor is $(\widehat K-f-rf')\widehat\gamma$. The base sum vanishes and $f+rf'=k$. This verifies the formula and the spacetime DEC. Thus the constraints induced on any spacelike graph satisfy the initial-data DEC.

Use the graph
\[
                 t=T(r,y)=f(R)^{-1}\tanh u(y)\,\psi(r-R)
\]
where $\psi(0)=0$, $\psi'(0)=1$, $|\psi'|\le1$ and $\psi$ vanishes beyond a small distance $\delta$ from zero. Such a smooth function on a half-interval is obtained by integrating a derivative initially one, then a negative bump of equal integral and amplitude at most one, and rescaling. On its support $|T|+|d_yT|=O(|r-R|)$ and $|fT_r|$ is bounded strictly below one in absolute value for small enough $\delta$, since $\sup|\tanh u|<1$. The induced metric is
\[
 g_-=\frac{dr^2}{f}+r^2\widehat\gamma-f\,dT^2 .
\]
Minimizing over radial velocity at any fixed angular velocity gives the angular quadratic form
\[
                r^2\widehat\gamma-
           \frac{f}{1-f^2T_r^2}\,(d_yT)^2.                         \tag{4}
\]
It is positive and at least $h^2\widehat\gamma$ when $\delta$ is small, by the fixed gap $R>h$ and the quadratic error near $R$. Away from the graph perturbation this bound holds immediately. The metric therefore dominates the pullback of $h^2\widehat\gamma$ by angular projection. Near $h$ use radial proper distance $z=\int_h^r f^{-1/2}\,dr$. Since $f$ has a simple zero, $r$ is smooth even in $z$ with $r'(0)=0$. Here $K_-=0$, and the inner sphere is totally geodesic with both null expansions zero.

At $R$ put $e_0=f^{-1/2}\partial_t$ and $e_1=\sqrt f\partial_r$. The graph's future unit normal and outward spacelike normal to the sphere are
\[
 n=\cosh u\,e_0+\sinh u\,e_1,\qquad
 \nu=\sinh u\,e_0+\cosh u\,e_1 .
\]
Along sphere tangents $X$, $\overline\nabla_X e_0=0$ and $\overline\nabla_X e_1=(\sqrt f/R)X$. Thus the induced metric is exactly $\gamma$ and
\[
                  H_-=s\cosh u,\quad P_-=s\sinh u,\quad\omega_-=du  \tag{5}
\]
since $2\sqrt{f(R)}/R=s$. This retains angular dependence at the join.

## 2. A strict jump and explicit smoothing

Use $+$ for the given exterior and $-$ for (5), with a common normal pointing toward infinity. We claim
\[
 H_- -H_+>\sqrt{(P_- - P_+)^2+|\omega_--\omega_+|_\gamma^2}.        \tag{6}
\]
In the two-dimensional Lorentz plane of $(H,P)$, boost both pairs by $-u$ to send the inner pair to $(s,0)$. The difference then has positive first component $s-D_u$ greater than the Euclidean norm of the remaining components, exactly by $s>Q_u$. The boost preserves that cone including the two one-form components.

Here is the smoothing detail, so no Penrose inequality with corners is needed. Use signed Gaussian distance $x$ on either side of the sphere, with metric $dx^2+\gamma_\pm(x)$ and common $\gamma_\pm(0)=\gamma$. Use covariant components of $K_\pm$ in these coordinates. Take a smooth increasing transition $\chi$ from 0 to 1 on $[-1,1]$, constant outside, with $\chi(-z)=1-\chi(z)$ and $\chi'\ge c\chi(1-\chi)$ there. For example use the logistic function of $z/(1-z^2)$ inside. Set
\[
 p=\chi(x/\varepsilon),\qquad
 a=\int_{-\infty}^x\chi(t/\varepsilon)\,dt,\qquad b=x-a .
\]
Then $a\ge0,\ b\le0,\ a'=p,\ b'=1-p$, and the unchanged parts outside the transition have the correct arguments by symmetry. In the transition $a\le2\varepsilon p$ and $|b|\le2\varepsilon(1-p)$. Take
\[
 \gamma_\varepsilon=\gamma_+(a)+\gamma_-(b)-\gamma,\qquad
 K_\varepsilon=p K_+(a)+(1-p)K_-(b).
\]
Use $dx^2+\gamma_\varepsilon$ for the new metric. It is smooth, agrees with the original pieces off the layer and is uniformly $C^0$-close to the joined metric.

Write the geometric density pair as
\[
 (\mathcal E,\mathcal J)=
 \big((R_g+(\operatorname{tr}K)^2-|K|^2)/2,\quad
              \operatorname{div}(K-(\operatorname{tr}K)g)\big).
\]
Its dependence on the highest normal derivatives is linear. In $\mathcal E$ the term is $-\tfrac12\operatorname{tr}_{\gamma_x}\gamma_x''$ with $\gamma_x$ denoting the slice metric. In $\mathcal J_x$ it is $-\operatorname{tr}_{\gamma_x}\partial_x K_{\rm tan}$ and in $\mathcal J_A$ it is $\partial_xK_{xA}$. These follow from the Gaussian scalar curvature identity $R_g=R_{\gamma_x}-|{\rm II}|^2-H^2-2\partial_xH$ and the divergence formula. The part proportional to $p'$ therefore equals
\[
 p'\big(H_--H_+,\ (P_--P_+,\omega_+-\omega_-)\big)
                  +O(\varepsilon p')                              \tag{7}
\]
in the scalar and normal/tangential splitting, using boundary values in the leading term. By (6) this has DEC margin at least $c_0p'$ for some $c_0>0$ once $\varepsilon$ is small.

For precision, all remaining terms equal $p$ times the original constraint pair at $a$ plus $1-p$ times that at $b$, up to $O(p(1-p))$ uniformly. Indeed first normal metric derivatives and $K$ are exact convex combinations, including tangential derivatives thereof. Second normal metric derivatives, after the $p'$ term, have weights $p^2,(1-p)^2$ differing from $p,1-p$ by $O(p(1-p))$. Undifferentiated slice metrics and their purely angular derivatives differ from the $+$ inputs by $O(\varepsilon(1-p))$ and from the $-$ inputs by $O(\varepsilon p)$. On these bounded jets smooth nonlinear expressions differ from the weighted sum by $O(p(1-p))$ by Taylor's formula. Changing the norms in the two original DEC inequalities to the new metric costs $O(\varepsilon p(1-p))$ after weighting. Consequently the DEC margin is at least
\[
                         c_0 p'-C p(1-p)\ge0
\]
for sufficiently small $\varepsilon$. This controls even the tails where $p'$ tends to zero. All constants here may depend on the chosen exterior, $s$ and $u$. The smoothed data have the original ADM vector.

## 3. Enclosing areas and the lower bound

In the joined metric before smoothing every full enclosing cut has area at least $4\pi h^2$. First consider a smooth cut transverse to the joining sphere and strictly outside the inner boundary. Let $U$ be the portion of the seam on the inner side of the cut. The part of the cut in the exterior together with $\Sigma\setminus U$ forms a competitor enclosing the original sphere, by adjoining the whole collar to the inner region. Smoothing the edges from outside and discarding unnecessary components costs arbitrarily little extra area. Outer-area-minimization gives
\[
                |\mathrm{cut}_{\rm ext}|\ge |U|_\gamma .
\]
The part in the collar projects onto $\Sigma\setminus U$, since every radial segment to such a point starts inside and ends outside. By (4) it has area at least $(h/R)^2|\Sigma\setminus U|_\gamma$. Adding proves the claim. A small outward displacement from the obstacle followed by transverse approximation handles contact and tangency, by continuity of area in the continuous metric. This argument applies to disconnected cuts and counts all frontier components.

The smoothed metric differs by a uniform multiplicative $1+o(1)$ on two-plane areas for fixed $s,u$. It follows that its minimum enclosing area is at least $(1-o(1))4\pi h^2$, uniformly in the cut. The resulting manifold is smooth with a compact weakly future outer trapped boundary, is complete up to that boundary and retains all end hypotheses. Apply the exterior inequality cited above and let $\varepsilon\to0$. We obtain $m_{\rm ADM}\ge h/2$. Take $s\downarrow Q_u$, then approach the infimum over $u$. Since this holds for each allowed original exterior it proves (1).

## 4. Attainment for the Hawking family

For (2) take $h=R(1-R^2q^2/4)$, $k=1$ and use (3) on $r\ge R$, with a round $\widehat\gamma$. This is Schwarzschild spacetime of mass $h/2$. Use the same graph construction on the outward half-interval with $u=v$. Formula (5) now gives exactly the prescribed data with $s=q$. The exterior is vacuum and agrees outside a compact set with the static Schwarzschild slice. In (4) the loss is $O((r-R)^2)$ whereas $r^2-R^2\ge2R(r-R)$, so the metric dominates the angular pullback of $R^2\widehat\gamma$ by choosing sufficiently small graph support. Every enclosing surface covers the sphere under projection, proving outer-area-minimization. Its ADM momentum is zero and its mass is $h/2$. This proves attainment and sharpness of the claimed lower bound.

## 5. Independent nonsharp estimate and comparison

Under the additional asymptotic conditions in [Allen, Bryden, Kazaras and Khuri, (1.3), Theorem 1.1](https://arxiv.org/pdf/2504.10641), one has the separate estimate
\[
                  m_B\ge \sqrt{16\pi/C_{\rm ABKK}}\ B
\]
for the infimum with those falloff conditions, where their universal constant is defined by $m\ge\sqrt{A/C_{\rm ABKK}}$. In addition to metric and tensor decay these conditions require $\mu,J=O(|x|^{-2a-2})$ and $\operatorname{tr}_g K=O(|x|^{-2a-1})$ for the same $a>1/2$. This conclusion does not require the sharp preprint.

Indeed double the smoothed manifold across the even, time-symmetric neck. This gives complete two-ended smooth DEC data. For a designated end take the outermost apparent horizon separating it from the other end as in that theorem (the central sphere is both a MOTS and MITS). Equivalently one starts with the central sphere as inner barrier and the far spheres as outer barriers for the outermost boundaries. Every enclosure of the separating horizon separates the ends. The area argument of Section 3 works for **all** separating cuts on the double. To see this before smoothing, let $a_1,a_2$ be the areas on the two seams belonging to the side of the second end. The first exterior contributes at least $a_1$, the second at least $4\pi R^2-a_2$, and the double collar at least $(h/R)^2|a_2-a_1|$ by projection of the symmetric difference. Their sum is at least $4\pi h^2$. Smooth approximation and the same limits prove the independent estimate.

[Ellithy, Kakkat and McCormick, Sections 5.1–5.2](https://arxiv.org/abs/2611.33076) use boosted data in a positive mass result, and fill-ins with controlled horizon area under extra restrictions for a Penrose-type estimate. The construction here realizes a variable boost on an actual spacelike collar, permits a full strict jump of momentum at the seam, and retains the explicit horizon radius through smoothing. For instance (2) includes $R=2$, $q=1/2$ and $v=(\log3)\cos\theta$, where $P$ changes sign and the sharp mass is $3/4$. The estimate need not give the Hawking mass on general nonspherical data. No general Hawking lower bound beyond the stated hypotheses is asserted.
