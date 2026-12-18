# A fixed-start limit and a strictly nonzero trace

Use the product foliation of a compact time slab times a flat coordinate three-torus. Compare tensors by translation of the coordinate frames within each slice. Weak limits below use a fixed smooth background volume and test tensors. These choices matter.

## Sufficient bounds

Take $\lambda_0=1$. Let $G(\lambda)=G[g^{(\lambda)}]$, and $U_{n:j}=A_n\cdots A_j$ acting on symmetric tensors. By linearity alone the requested expression is exactly
$$G(\lambda_n)-U_{n:1}G(1).$$
Indeed adjacent transported terms cancel in order without commuting any operators. It suffices to control the end curvature and the action of the averaging product on the *initial* curvature. The metric relation alone does not determine that second action.

Here is one set of checkable bounds. Use a Banach space $X$ such as continuous tensor components with the supremum norm. Suppose the metrics and inverses are bounded and uniformly nondegenerate and $g^{(\lambda)}\to g^{(0)}$ in $C^2$, so the first term converges in $X$. Alternatively just require distributional convergence of the Einstein tensors to $G_*$. Let $B(b,a)$ be a uniformly bounded exact evolution on $X$ for $0<b\le a\le1$, composing at intermediate scales, with a strong endpoint $B(0,1)$. Suppose all suffix products are bounded by $M$ and
$$\|(A_j-B(\lambda_j,\lambda_{j-1}))B(\lambda_{j-1},1)G(1)\|_X
\le C|\lambda_j-\lambda_{j-1}|^{1+\delta},\qquad \delta>0.$$
Expanding the product difference one factor at a time bounds the propagated error by $MC\,\mathrm{mesh}^{\delta}$. This proves partition independence even in a diagonal limit with final scale going to zero at arbitrary speed. The answer is $G_*-B(0,1)G(1)$. With exact composition no local estimate is needed.

## Einstein hierarchy

Take dust-scale expansion $a(t)=t^{2/3}$ for $1\le t\le2$, vanishing cosmological constant, spatial periods $2\pi$, and
$$g^{(\lambda)}=-dt^2+a^2 f_\lambda\,\delta_{ij}dx^i dx^j,\qquad f_\lambda=1+\epsilon\lambda\cos x^1.$$
Average all covariant components by the spatial heat semigroup at diffusion time $\log(\lambda_{j-1}/\lambda_j)$. This is a normalized positive spatial convolution, maps each metric exactly to the next, composes, and converges strongly to spatial averaging $P$ on continuous components. This follows first on trigonometric polynomials then by uniform density and contraction. The scale is the remaining amplitude. Close to zero, small absolute changes in this parameter need not be small diffusion steps. The exact evolution covers this case. The endpoint metric is homogeneous.

Define the matter by $8\pi G_N T_{\mu\nu}=G_{\mu\nu}$ in each solution. It is a conserved comoving anisotropic fluid. Indeed with $h=f\delta$ the spatial metric before the scale factor,
$$G_{00}=3H^2+R_h/(2a^2),\quad G_{0i}=0,\quad
G_{ij}=G[h]_{ij}-(2\dot H+3H^2)a^2h_{ij}.$$
These follow by the warped product curvature formulas ($R_{00}=-3\ddot a/a$, $R_{ij}=R[h]_{ij}+(a\ddot a+2\dot a^2)h_{ij}$). The last expansion coefficient vanishes. The density at zero amplitude has positive uniform lower bound and all principal pressures vanish. Curvature corrections in the orthonormal frame are uniformly $O(|\epsilon|)$ on the slab since the spatial metric and its first two derivatives are uniformly close to flat. Thus for all sufficiently small nonzero amplitudes the density strictly exceeds the absolute value of every principal pressure, and the strong energy condition also holds. The Bianchi identity gives local conservation. No exotic negative-density source is used. This specifies stress tensors obeying standard energy conditions, not a single prescribed perfect-fluid equation of state at every scale. The question averages metrics; it does not require the new matter tensor itself to be the average of the preceding one.

## Trace

Set $f=f_1=e^{2u}$. In three spatial dimensions $\delta^{ij}G[h]_{ij}=-f R_h/2$. Therefore
$$\mathrm{tr}_{g^{(0)}}(G(0)-PG(1))=\frac{1}{2a^2}P[(1+f)R_h].$$
Use $R_h=e^{-2u}(-4\Delta u-2|\nabla u|^2)$ and periodic integration by parts. This gives exactly
$$-\frac{1}{2a^2}P[(10 e^{-2u}+2)|\nabla u|^2]<0.$$
The result is of order $\epsilon^2$ and holds with smooth scale convergence. Thus relaxing endpoint derivative assumptions certainly permits nonzero trace of the **fixed-start compounded tensor**. It is not a counterexample to the trace theorem for a weak-limit effective source. Here $G(g^{(0)})-\mathrm{wlim}_{\lambda\to0}G(g^{(\lambda)})=0$. The transported initial curvature is a different quantity. A requirement of shrinking the initial amplitude as well would remove this example in that joint limit.

The script checks the integrated trace both ways and tests composition on several decreasing partitions.
