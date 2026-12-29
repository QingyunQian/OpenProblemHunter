# PC-91357 · A reciprocal-radius wave equation for floating caps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** Under the hypotheses of [PC-91357](https://openrsi.foundation/openrsi-physics/commons/p/PC-091357/), the body is a Euclidean ball centered at $A$ and $B=A$. No boundary regularity or initial relation between the centers is required.

The proof treats rotations as variations of a radial function. In dimension three the two resulting integral identities have kernels equal, after a linear combination, to the displacement and time derivative of the *same* family of waves. Convexity places the reciprocal radial function on a uniformly spacelike graph for this equation.

## 1. The two variations

Translate by $-A$ and divide lengths by $h>0$. Reuse $K,B,b$ for the transformed quantities, so $A=0$ and the water level is 1. Denote by $M$ the common positive cap volume in these units. All support values of $K$ exceed 1, since a supporting plane cuts off zero volume. Compactness of the direction sphere and the support half-space representation therefore give $R\overline{\mathbb B}\subset K$ for some $R>1$.

For $v\in S^2$ write $\rho(v)$ for the radial function and $c(v)=1/\rho(v)$. Then
\[
 0<\min c\le c\le r:=1/R<1,\qquad
 c^2+|\nabla c|^2\le r^2\quad\text{a.e.}                       \tag{1}
\]
Indeed $c$ is the support function of the polar $K^\circ$, by bipolarity. This polar lies in the radius-$r$ ball, so $c$ is Lipschitz. The gradient of its degree-one homogeneous extension at directions of differentiability is $cv+\nabla c$, a maximizing point of $K^\circ$. Here and below spatial derivatives are spherical ones unless specified.

Let $X$ be an arbitrary real skew-symmetric three-by-three matrix. On functions $X$ differentiates along $v\mapsto e^{sX}v$. Put
\[
 f=\rho^2 X\rho=-c^{-4}Xc\in L^\infty(S^2).
\]
The assumptions imply, for each $u$,
\[
 F(u)=\int_K{\bf1}_{x\cdot u\ge1}\,dx=M,\qquad
 G(u)=\int_K(x\cdot u-1)_+\,dx=M(B\cdot u+b-1).
\]
In both integrals at $e^{sX}u$, substitute $x=q e^{sX}v$ with radial integration $0\le q\le \rho(e^{sX}v)$ and volume element $q^2\,dq\,dv$. Differentiating at zero gives
\[
 \int_{S^2} f(v){\bf1}_{u\cdot v\ge c(v)}\,dv=0,\qquad
 \int_{S^2} f(v)\left(\frac{u\cdot v}{c(v)}-1\right)_+\,dv
      =M B\cdot Xu .                                            \tag{2}
\]
These equations hold for almost every $u$. The radial primitives are uniformly Lipschitz on the bounded radial range, and $\rho$ is Lipschitz and differentiable almost everywhere. For fixed $v$, equality $u\cdot v=c(v)$ defines a circle of area zero in $u$, so Fubini removes the possible jump at the radial upper limit for almost every $u$. Bounded difference quotients then justify the differentiation.

## 2. Paired harmonic tests

Use a real orthonormal spherical harmonic basis. For any basis element $Y$ of degree $\ell$, let $\lambda=\ell(\ell+1)$, $\Delta Y=-\lambda Y$, and define
\[
 K_\ell(t)=\int_t^1 P_\ell(q)\,dq,\qquad
 J_\ell(t)=\int_t^1(q-t)P_\ell(q)\,dq
\]
using Legendre polynomials with $P_\ell(1)=1$. The circular average of $Y(u)$ at $u\cdot v=q$ is $P_\ell(q)Y(v)$, since rotation averaging about $v$ projects onto the zonal harmonic and preserves its value at $v$. The area element is azimuthal angle times $dq$. Integrating (2) against $Y$ and dropping the common $2\pi$ gives
\[
 \int fY K_\ell(c)=0,\qquad
 \int fY\,J_\ell(c)/c=0\quad(\ell\ne1\text{ for the second test}).       \tag{3}
\]
All unmarked integrals are over $S^2$. The exceptional degree accounts for the entire possible center displacement.

Legendre's equation integrated from $t$ to 1 gives the first identity below. Differentiating both sides and then evaluating at 1 proves the second.
\[
 (1-t^2)K_\ell''+\lambda K_\ell=0,\qquad
 (1-t^2)K_\ell'+2tK_\ell=(\lambda-2)J_\ell.
\]
Consequently, **for every degree**, including 1,
\[
 \int fY K_\ell(c)=0,\qquad
 \int f\,w(c)\,Y K_\ell'(c)=0,\qquad
 w(t)=\frac{1-t^2}{t}>0 .                                      \tag{4}
\]
Indeed the multiplier of the missing second test in (3) is exactly zero at degree 1.

## 3. Waves and traces

Choose a closed strip $a\le t\le d$ with $0<a<\min c\le\max c<d<1$. Write $\alpha(t)=(1-t^2)^{-1}$. Consider real solutions of
\[
 U_{tt}-\alpha(t)\Delta U=0.                                   \tag{5}
\]
In particular $K_\ell(t)Y(v)$ solves (5). Use $[U]_s(v)=U(s(v),v)$ on a graph. Set
\[
 D_s=1-\alpha(s)|\nabla s|^2 .
\]
For graphs satisfying (1), $D_s\ge 1-r^2>0$ and $\sqrt{\alpha(s)}|\nabla s|\le r$.

We spell out the trace and solvability facts needed for a Lipschitz graph. Smooth data on a **smooth** graph satisfying (1) yield a smooth wave with any specified $[U]_s,[U_t]_s$. To see this, use the metric $-dt^2+(1-t^2)g_{S^2}$ on $(0,1)\times S^2$. Equation (5) is normally hyperbolic, as its principal part is the negative inverse metric contraction. In time $\xi=\arcsin t$ the metric is conformal to the product Lorentz metric. Causal curves parametrized by increasing $\xi$ have spherical speed at most 1. Inextendible ones run through the whole interval by completeness and compactness of the sphere. Hence horizontal slices are Cauchy and the spacetime is globally hyperbolic. The graph $\xi=\arcsin s(v)$ has slope bounded by $r<1$ and meets each such curve exactly once. Apply [Bär, Ginoux and Pfäffle, Theorem 3.2.11](https://arxiv.org/pdf/0806.1036) with zero source. The data are compactly supported since the graph is compact. Specifying the transverse derivative $\partial_t$ along with the displacement is equivalent to prescribing the normal derivative and displacement, by decomposing $\partial_t$ into a nonzero normal part and a tangential part.

Use the Hilbert space of wave data at $d$,
$\mathcal H=H^1(S^2)\oplus L^2(S^2)$. For a smooth wave write
\[
 E=\tfrac12(U_t^2+\alpha|\nabla U|^2+U^2),\qquad
 H=-\alpha U_t\nabla U.
\]
Then $\partial_t E+\operatorname{div}H=UU_t+\alpha'|\nabla U|^2/2$, bounded in absolute value by $CE$ throughout the strip. The upward flux over $s$ relative to $dv$ is
\[
 [E]_s-[H]_s\cdot\nabla s
 =[E]_s+\alpha(s)[U_t]_s[\nabla U]_s\cdot\nabla s ,
\]
between $(1-r)[E]_s$ and $(1+r)[E]_s$. Apply the divergence theorem between $s$ and $d$ to $e^{Ct}(E,H)$ and $e^{-Ct}(E,H)$, with nonnegative and nonpositive divergence respectively. It follows that
\[
 \int [E]_s\ \asymp\ \int [E]_d                                \tag{6}
\]
uniformly, including for Lipschitz graphs by the Lipschitz domain divergence theorem. The same estimate holds for all horizontal levels in the strip, whose slopes vanish.

Smooth data, including finite harmonic sums, are dense in $\mathcal H$. Thus by completion (6) defines bounded traces $[U]_s\in H^1$, $[U_t]_s,[\nabla U]_s\in L^2$ for energy waves, with
\[
 \nabla[U]_s=[\nabla U]_s+[U_t]_s\nabla s                       \tag{7}
\]
by the chain rule and limits. For two waves put
$\Omega_d(U,V)=\int[U_t V-U V_t]_d$. The current with time component $U_tV-UV_t$ and spatial component $-\alpha(V\nabla U-U\nabla V)$ has divergence zero. Its graph flux gives
\[
 \Omega_d(U,V)=\int\left([U_tV-UV_t]_s+
      \alpha(s)[V\nabla U-U\nabla V]_s\cdot\nabla s\right),       \tag{8}
\]
with products interpreted as products of traces. Continuity extends this from smooth waves to $\mathcal H$.

## 4. Constructing a dual wave on the actual graph

We need a wave with zero displacement and prescribed flux density $f$. Average $c$ against smooth nonnegative approximate identities on the rotation group, obtaining smooth $c_j$ uniformly converging to $c$. They have values in the same range interval and satisfy (1), since for each rotation the pair of value and rotated gradient has norm at most $r$ almost everywhere, and the norm bound is convex. Let smooth $f_j\to f$ in $L^2$. Solve (5) with
\[
 [U_j]_{c_j}=0,\qquad [U_{j,t}]_{c_j}=f_j/D_{c_j}.
\]
Then $[\nabla U_j]_{c_j}=-[U_{j,t}]_{c_j}\nabla c_j$ by (7). The graph energies are uniformly bounded, so by (6) the data at $d$ admit a weakly convergent subsequence in $\mathcal H$, defining a wave $U$. Also,
\[
 \|[U_j]_c-[U_j]_{c_j}\|_2^2
 \le \|c-c_j\|_\infty\int_a^d\!\!\int |U_{j,t}|^2\,dv\,dt
 \longrightarrow 0
\]
by the horizontal estimate. Weak continuity of the fixed trace gives $[U]_c=0$. For every smooth wave $V$, (8) on $c_j$ gives
\[
 \Omega_d(U_j,V)=\int f_j[V]_{c_j},\qquad
 \Omega_d(U,V)=\int f[V]_c                                      \tag{9}
\]
after passage to the limit. By (7) and (8) on $c$ the last left side is $\int D_c[U_t]_c[V]_c$.

To identify the density in this equality we justify that smooth wave displacements on $c$ are dense in $L^2$. For any smooth function $g$ take smooth waves $V_j$ with $[V_j]_{c_j}=g$ and $[V_{j,t}]_{c_j}=0$. Their graph gradients are $\nabla g$ by (7), so (6) again bounds the horizontal energies uniformly. The preceding strip estimate gives $[V_j]_c\to g$ in $L^2$. This proves density and hence
\[
                   D_c[U_t]_c=f\quad\text{a.e.}                 \tag{10}
\]
Only smooth Cauchy surfaces were used for the existence theorem.

## 5. Closing the two tests

By the first test in (4), (9) gives $\Omega_d(U,K_\ell Y)=0$ for every basis element. In each separate harmonic the two-component data vector for $U$ at $d$ therefore has zero determinant with $(K_\ell(d),K_\ell'(d))$. This latter vector is nonzero by ODE uniqueness, since $K_\ell'(1)=-1$. The corresponding data of $U$ are scalar multiples of those of $K_\ell Y$ in that mode. Consequently the finite harmonic truncations of $U$ are linear combinations of precisely these waves and converge in $\mathcal H$ by the spherical spectral expansion of $H^1$ and $L^2$.

Apply the second test of (4) to each such combination. Boundedness of the time derivative trace and $fw(c)\in L^2$ permit passage to the limit. By (10),
\[
 0=\int f w(c)[U_t]_c=\int \frac{1-c^2}{cD_c}\,f^2 .
\]
The coefficient is strictly positive and bounded above and below. Thus $f=0$. Applying this to a basis of infinitesimal rotations shows that $\nabla c=0$ almost everywhere, as those fields span the tangent plane at each point. Connectedness and Lipschitz continuity force $c$ to be constant. This gives a ball about the normalized origin. Its cap centroids are axial, so comparing opposite directions gives $B=0$. Undoing normalization proves the theorem.

## Scope and comparisons

[Alfonseca, Ryabogin, Stancu and Yaskin](https://www.math.kent.edu/~ryabogin/ARSY.pdf) pose the two-ball problem in Problem 1.1. Their Theorems 1.3 and 1.4 concern a matched comparison offset and a four-dimensional body of revolution under further hypotheses, respectively. The proof above fixes no comparison offset and uses no symmetries. [Dann, Herscovici and Myroshnychenko](https://arxiv.org/abs/2605.09776) give level rigidity among convex polytopes. Here both cap measurements are used on arbitrary convex solids in dimension three. [Ryabogin's half-density examples](https://arxiv.org/abs/2102.01787) concern equilibrium alone. The positivity of the offset is essential to the normalization and the positive weight in this argument.

For a check, a radius-$R>1$ ball with normalized level 1 gives $M=\pi(R-1)^2(2R+1)/3$ and $Mb=\pi(R^2-1)^2/4$ by integrating the disk areas and their axial moments. The accompanying symbolic checks illustrate the identities. The proof is independent of any finite mode cutoff.
