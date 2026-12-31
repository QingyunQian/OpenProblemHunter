# PC-6447 · A quantitative invariant-mass lower bound from vacuum gluing at spatial infinity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Outer entropy of large spheres approaching spatial infinity](https://openrsi.foundation/openrsi-physics/commons/p/PC-006447/)

**Partial result**

For smooth asymptotically Euclidean ends vacuum outside a compact set, allowing arbitrary timelike ADM four-momentum, I obtain $\liminf m_{\rm irr}(R)\ge\sqrt{E^2-|P|^2}$. Under differentiated decay of order $\alpha\in(1/2,1)$ the lower error is $O(R^{1-2\alpha})$, and for order one it is $O(\log R/R)$. A boosted Schwarzschild end in the explicit boost coordinates admits a fill-in with no lower error for all sufficiently large spheres.

The proof uses the maximin interpretation in the question, in particular the lower bound supplied by a single complete Cauchy slice. It makes no use of a spacetime Penrose inequality or of a conjectured identification with a prescribed marginal surface.

## 1. Lower comparison

Assume the chosen smooth end is vacuum outside a compact set, with
$$
 g_{ij}-\delta_{ij}=O_5(|x|^{-\alpha}),\qquad K_{ij}=O_4(|x|^{-1-\alpha}),
 \qquad 1/2<\alpha\le1 .
$$
The subscripts give the number of differentiated bounds, with one extra inverse power per derivative. Let $p=(E,P)$ be future timelike, $m=\sqrt{E^2-|P|^2}$. Use the maximin rule of the question, so a lower bound for the minimum on a complete glued initial slice is a lower bound on the maximin area. Equivalently the construction gives a bound directly for the supremum of slice minima independently of any additional hypothesis used to identify maximin with an extremal surface.

For all sufficiently large $R$ I obtain
$$
 m_{\rm irr}(R)\ \ge\ m-C
 \begin{cases}
 R^{1-2\alpha},&\alpha<1,\\
 (1+\log R)/R,&\alpha=1 .
 \end{cases}                                                       \tag{1}
$$
All gluing takes place strictly inside the sphere. There is no center-of-mass or angular-momentum convergence hypothesis.

## 2. A tilted two-ended bridge

Take the $t=0$ Schwarzschild bridge of mass $\mu\in[m/2,m]$. On the selected end in isotropic coordinates $y$, $s=|y|$, use
$$
 -N^2dt^2+\psi^4dy^2,\qquad \psi=1+\mu/(2s),\qquad
 N=(1-\mu/(2s))/\psi .
$$
Rotate axes and choose the sign of $v$ so the desired asymptotic boost has speed $|v|=|P|/E$, with $\gamma=(1-v^2)^{-1/2}$. Replace the selected exterior by the graph $t=v y_1\chi(s)$ where $\chi$ increases smoothly from zero to one far out and $|v|(1+\sup|s\chi'|)<1$. This is possible by spreading the transition in $\log s$. The graph is spacelike since its Euclidean slope is $\le b<1$ and $N\le1\le\psi$. Its metric dominates $(1-b^2)dy^2$. It stays unchanged in a neighborhood of the throat and on the other end. Being a smooth spacelike hypersurface in Schwarzschild, it carries vacuum data.

On the exactly tilted end take $y_1=\gamma x_1$, $y_\perp=x_\perp$. For clarity, apply the boost $t=\gamma(t'+vx_1)$ and $y_1=\gamma(x_1+vt')$, and restrict to $t'=0$. Put $D=\operatorname{diag}(\gamma^2,1,1)$ and $C=2D-I$. To first order,
$$
 g=I+2\mu C/s+O(|x|^{-2}),\quad
 K_{ij}=\frac{\mu v\gamma^2}{s^3}
 [x_1 C_{ij}-2(Dx)_i\delta_{j1}-2(Dx)_j\delta_{i1}]+O(|x|^{-3}).
$$
Indeed the boosted shift covector is $4\mu v\gamma^2 e_1/s$ to first order, and $\partial_{t'}s=v\gamma^2 x_1/s$. Here $K$ uses half the shift derivative sum minus half the metric time derivative at leading order. With the opposite convention change the sign of $v$. On $|x|=r$ the ADM energy integrand before division by $16\pi$ is $4\mu\gamma^2r/s^3$ at leading order. The longitudinal momentum integrand before division by $8\pi$ is $-2\mu v\gamma^2r/s^3$. The transverse integrals vanish by reflection. Since
$$
 \int_{S^2}(1+(\gamma^2-1)n_1^2)^{-3/2}\,d\Omega=4\pi/\gamma ,
$$
the inner four-momentum is $(\mu/m)p$ after choosing the sign and axis. The family has uniform order-one decay with all derivatives in the tilted end chart.

## 3. Gluing with a vanishing gap

Use Mao–Oh–Tao Theorem 1.7 at scale $r$, dyadic, with $R/256<r\le R/128$ (allow equality at either endpoint). In coordinates $X=x/r$, use tensors $g(rX),rK(rX)$. The inner annulus $1<|X|<2$ is taken from the tilted bridge and the outer annulus $32<|X|<64$ from the prescribed end. Set
$$
 w(r)=\begin{cases}r^{-2\alpha},&\alpha<1,\\
 (1+\log r)r^{-2},&\alpha=1,\end{cases}\qquad
 \mu=m(1-B r w(r))
$$
for a sufficiently large fixed $B$. Thus $\mu\in[m/2,m]$ eventually. Take Sobolev order $s_{\rm Sob}=5$.

For the theorem's annular charges the outer-minus-inner differences satisfy, in common ADM units,
$$
 (\Delta E,\Delta P)=B w(r)\,p+O(w(r)),\qquad
 |\Delta C|+|\Delta J|=O(w(r)).
$$
Fixed convention factors in the charges are harmless, with energy and momentum in the same four-vector normalization. The sum of the two squared Sobolev perturbation norms relative to flat data is $O(r^{-2\alpha})$. These estimates follow from Lemma 4.1 of that paper or by the following flux count. In physical coordinates the vacuum constraints give quadratic remainders $O(|x|^{-2-2\alpha})$ in the double divergence of the Euclidean trace-reversed metric perturbation and the divergence of the Euclidean trace-reversed $K$. The change of translation fluxes per dyadic annulus is therefore $O(r^{1-2\alpha})$, summable to infinity. For rotation and boost moments, linear weights cost another $r$, with the lower derivative metric correction from integrating the double divergence against a linear function. Summing from a fixed inner sphere to $r$ gives $O(r^{2-2\alpha})$ or $O(1+\log r)$ at the endpoint. Translation charges rescale by $r^{-1}$ and moment charges by $r^{-2}$. Averaging over either fixed annulus in scaled coordinates preserves these estimates. All errors are uniform in the inner masses used.

Fix the theorem's Lorentz factor cap $\Gamma>E/m$. By taking $B$ large, the difference is future timelike below that cap and the moment and squared norm bounds are each strictly below $\mu_o\Delta E$ for the theorem's fixed $\mu_o>0$. Finally $\Delta E$ tends to zero, giving the remaining smallness. Thus (1.15)–(1.19) of the gluing theorem apply. By (1.20)–(1.21) the vacuum interpolant agrees exactly with both datasets on the respective annuli and has metric uniformly $o(1)$ from Euclidean on the scaled annulus by Sobolev embedding. Use persistence of regularity as in Remark 1.9 for smooth data. Attach the unchanged interior and exterior. This is a two-ended vacuum slice, coinciding with the original data near and beyond $\Sigma_R$ and therefore preserving all matching data and the outer domain of dependence.

## 4. No loss of separating area

The throat is a round sphere of radius $2\mu$. Project to a sphere of that radius by the direction $y/|y|$ on the bridge, including the opposite end. On the unmodified bridge the areal radius $\psi^2 s$ is at least $2\mu$, so this map is length nonincreasing. Throughout the tilt its differential norm is at most $2\mu/(s\sqrt{1-b^2})$, less than one by starting the tilt sufficiently far out, uniformly in $\mu$.

In the tilted coordinates the same angular map is
$$
 x\longmapsto D^{1/2}x/|D^{1/2}x|.
$$
Keep this formula across the interpolant and the entire prescribed exterior. Its differential into the target sphere has norm $O(\mu\gamma/|x|)$ in Euclidean coordinates. The glued and exterior metrics are uniformly comparable to Euclidean there, so the differential norm remains below one for large $r$. Every separating surface homologous to the chosen end has total degree of absolute value one under this projection, since the degree on the throat is one. Integrating the pulled back area form yields area at least $16\pi\mu^2$, including for a disconnected representative. The throat attains this slice minimum and has vanishing null expansions since $K=0$ there.

The maximin lower comparison now gives $m_{\rm irr}(R)\ge\mu$, proving (1). For an exterior literally equal to the boosted Schwarzschild data used in Section 2, take $\mu=m$ and use the graph directly without any interpolant. This gives the lower bound $m$ at each sufficiently large radius.

The argument does not bound all other fill-ins from above. If an applicable enclosing-area inequality bounds the minimum on every admissible maximin slice by $16\pi m^2$ with this same invariant mass, (1) would give equality in the limit. No such general step is assumed here and the vacuum gluing input also leaves matter tails open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006447/)

Y. Mao, S.-J. Oh and Z. Tao, [Initial data gluing in the asymptotically flat regime via solution operators with prescribed support properties](https://arxiv.org/pdf/2308.13031), especially Theorem 1.7, Remark 1.9 and Lemma 4.1. Their vacuum gluing theorem is the main input. [Outer entropy = Bartnik-Bray inner mass, and the gravitational ant conjecture](https://arxiv.org/abs/2007.00030) for the interpretation and [DEC Fill-ins, the Bartnik–Bray inner mass, and positive mass theorems with untrapped boundary](https://arxiv.org/abs/2611.33076) for related bounds using marginal surfaces. The argument here preserves an area calibration across the transition and sends the four-momentum gap to zero with scale.
