# PC-13649 · Weak forced inertial waves on a fixed leading jet and the first stress-driven mean correction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Controlled quasilinear limit for rotating turbulence with a condensate](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

**Partial result**

On a fixed interval of jet turnover times I compare the full and quasilinear systems for a weak packet on a jet fixed at leading order with Coriolis frequency $N^{1/3}$, forcing wavelength of order $1/N$, wave amplitude $\delta=N^{-6}$ and viscosity $\delta^2/24$. Both systems agree to $o(\delta)$ in wave velocity and $o(\delta^2)$ in the mean at jet scales. The limiting wave work on the jet, in units of $\delta^2$, starts at $1/24$, twice the viscous loss. The shear enters the leading wave energy equation with the opposite transfer. The rescaled change in the mean does not enter the limiting wave equation.

I withdraw the full-solution claim. This construction does not give a two-way limiting system in which an evolving mean changes the leading wave dynamics. The forcing is prescribed and the initial packet is well prepared.

**Scope after review.** The leading-order jet is frozen at $U=\sin y$. Equation (1) has no dependence on $M$. The stress drives the first change of the jet and accounts for leading exchange of wave energy. The limiting response is one-way. A leading-order coupled evolution with feedback from the changing mean to the waves is still open here.

## 1. Scales and what converges

Use the $2\pi$ torus in $(x,y,z)$ with vertical rotation. Write $Jv=e_z\times v$ and use Coriolis term $R Ju$ on the left. For integers $N\to\infty$ put
$$
 R=N^{1/3},\qquad \delta=N^{-6},\qquad
 \nu=\kappa\delta^2,\qquad \kappa=1/24 .
$$
The jet is $U(y)e_x$ with $U=\sin y$, so its Reynolds number is $24N^{12}$ in wavenumber units. Work on $0\le t\le1$. Use normalized spatial integrals. The vertical average is denoted by an overbar, $Q=I-\overline{(\cdot)}$, and $\mathbb P$ denotes the Leray projector. The quasilinear system deletes just $\mathbb P Q((Qu\cdot\nabla)Qu)$ from the full projected left side.

All fields will depend only on $x+z,y,t$. The mean thus depends only on $y,t$, and its $y$ component is zero by incompressibility and zero total momentum. The mean Coriolis term is a pressure gradient. The base jet is a steady rotating Euler solution. For both equations write
$$
 u=U e_x+v,\qquad w=Qv,\qquad m=\bar v .
$$
We show the two $w$ agree to $o(\delta)$ uniformly in time in $L^2$, and the two $m$ to $o(\delta^2)$ uniformly in $H^{-3}$, in particular in every fixed set of jet modes. The limiting equation for $m/\delta^2$ retains both stress and viscosity. This scale captures an order-one fraction of the wave energy. The leading jet itself changes only a little in this regime.

## 2. A prescribed short-wave packet

Define
$$
 \Phi=x+y+z-tU(y),\quad q=\nabla\Phi=(1,b,1),\quad
 b=1-tU',\quad D=|q|^2=2+b^2,\quad P_q=I-qq^T/D.
$$
Let $a(t,y)$ solve
$$
 a_t=a-P_q(U'a_y e_x+R Ja)-q(q_t\cdot a)/D,\qquad
 a(0,y)=(1-\tfrac12\cos y)(1,0,-1)/\sqrt2,                 \tag{1}
$$
where $a_y$ in the product denotes the **component**, not a derivative. This preserves $q\cdot a=0$. On $q^\perp$ the rotation term is skew. Consequently $a$ is bounded and $\partial_y^j a=O_j((1+R)^j)$, $\partial_t\partial_y^j a=O_j((1+R)^{j+1})$ for each fixed $j$. For instance in a smooth orthonormal frame of $q^\perp$ the leading coefficient is skew, so the differentiated bounds follow successively by variation of constants. A frame exists explicitly with first vector $(1,0,-1)/\sqrt2$ and second given by crossing $q/\sqrt D$ with the first.

Make an exactly solenoidal trial wave
$$
 W=\operatorname{Re}\nabla\times\left[\frac{i}{N}
        \frac{q\times a}{D} e^{iN\Phi}\right]
   =a\cos(N\Phi)+O((1+R)/N).
$$
Use the initial perturbation $\delta W(0)$ and applied force $\delta W(t)$. This is prescribed from (1), independently of the solution. The growth term $+a$ models resonant forcing. One can and will project this force onto $N\le |k|\le 6N$. Indeed $k_x=k_z=\pm N$, and the discarded tail is smaller than any power of $N$ in each fixed Sobolev norm. For $|k_y|>5N$, integrate the $y$ Fourier coefficient of each carrier by parts with phase derivative $\pm Nb-k_y$, bounded away from zero by a constant times $|k_y|$. Each integration costs at most $C_j(1+R)/|k_y|$ using the derivative estimates and $|\partial_y^j b|\le C_j$. Taking arbitrarily many integrations proves the assertion. Denote the truncated wave by $W_f$.

Let $\mathcal L=\partial_t+U\partial_x$. Since $\mathcal L\Phi=0$, (1) gives
$$
 \left\|\mathbb P\left[\mathcal L W+U'W_y e_x+RJW
   -\nu\Delta W-W_f\right]\right\|_2
 \le C\left((1+R)^2/N+\nu N^2\right)=o(1).                \tag{2}
$$
Here too $W_y$ is a component. To verify the estimate, the leading amplitude left over is $q c$ with $c=O(1+R)$, $\partial_y c=O((1+R)^2)$. Subtract the gradient of $c\sin(N\Phi)/N$ before projecting. The curl correction costs $O((1+R)^2/N)$ after either $\mathcal L$ or rotation. This proves (2) without a long-time wave approximation.

## 3. Bounds on the full and quasilinear equations

In either system the perturbation satisfies
$$
 \sup_t\|v(t)\|_{H^4}\le C\delta N^4,\qquad
 \sup_t\|v(t)\|_2\le C\delta .                             \tag{3}
$$
Here are the estimates justifying uniform existence. In $H^4$, rotation contributes zero, diffusion is nonpositive and the terms linearized about $U$ cost $C\|v\|_{H^4}^2$ by commuting derivatives through $U$ and integrating the top transport by parts. The quadratic cost is bounded by $C\|v\|_{H^4}^3$ by the same cancellation and the Sobolev product estimate. For the deleted term this estimate applies separately, since the projections move to the test function, leaving the same transport estimate on $w$. The sources cost at most $C(\delta N^4+\nu)\|v\|_{H^4}$. The initial norm is $O(\delta N^4)=o(1)$, so the scalar differential inequality closes by bootstrap on the fixed interval. In $L^2$ the quadratic terms cancel exactly and the source is $O(\delta+\nu)$. These estimates also hold for Fourier Galerkin approximations. They give classical solutions through time one by the usual compactness argument at each fixed $N$ and uniqueness by the $L^2$ difference estimate, including the projected quadratic term.

All perturbation quadratic terms, retained or deleted, are therefore $O(\delta^2 N^4)=o(\delta)$ in $L^2$, using $\|v\|_\infty\|\nabla v\|_2$ or $\|v\|_2\|\nabla v\|_\infty$ and (3) with the latter choice. Applying the linearized $L^2$ estimate to the fluctuation equation and (2) gives, for both systems,
$$
 \sup_t\|w/\delta-W\|_2\le
 C\left(\delta N^4+(1+R)^2/N+\nu N^2\right)=o(1).           \tag{4}
$$
In particular the two normalized stresses $\overline{w_i w_y}/\delta^2$ agree up to $o(1)$ in $L^\infty_t L^1_y$. They equal $a_i a_y/2+o(1)$ in this norm by averaging the carrier. The distinction between an error $o(\delta)$ in the waves and $o(\delta^2)$ in their products is important for the mean.

For $i=x,z$ both systems have exactly
$$
 \partial_t(m_i/\delta^2)=\kappa U''\,{\bf1}_{i=x}
   +\nu\partial_y^2(m_i/\delta^2)-\partial_y(\overline{w_iw_y}/\delta^2).
                                                               \tag{5}
$$
There is no direct jet forcing. The heat semigroup is contractive, and $\partial_y:L^1\to H^{-2}$ in one dimension, so (4) already gives the claimed difference estimate. For the limit one can drop the heat semigroup in Duhamel's formula at cost $O(\sqrt\nu)$ in $H^{-3}$ by $|1-e^{-\nu k^2 t}|\le\sqrt\nu |k|$. The initial mean perturbation vanishes.

## 4. The averaged stress is nonzero

In the frame from §2, $P_q J$ is a planar rotation generator times $1/\sqrt D$. Remove its fast rotation by angle $-R\int_0^t D^{-1/2}ds$. In this rotating frame the remaining coefficients are uniformly bounded, including the frame derivative. Thus the amplitude coordinates and their time derivatives there are bounded uniformly. The traceless symmetric part of $aa^T$ within the plane oscillates at twice the fast phase. Integration by parts in time, using $D^{-1/2}$ bounded below, gives
$$
 \int_0^t \big(aa^T-|a|^2P_q/2\big)\,ds=O(1/R)
$$
uniformly in $y,t$ and also after multiplication by a fixed smooth weight. Taking the inner product in (1) gives
$\partial_t |a|^2=2|a|^2-2U'a_x a_y$.
The integral estimate and Gronwall imply uniform convergence of $|a|^2$ to
$$
 E=(1-\tfrac12\cos y)^2 e^{2t}\sqrt{3/D},\qquad
 E_t=(2+U'b/D)E .
$$
Hence the limiting equation for $M_i=\lim m_i/\delta^2$ from (5) is
$$
 \partial_t M_i=\kappa U''\,{\bf1}_{i=x}
   -\partial_y S_{iy},\qquad S_{iy}=(E/4)(P_q)_{iy},
 \qquad M_i(0)=0 .
$$
Stress convergence here is after time integration, as required for the mean equation. The work on the original jet has limiting rate
$$
 \langle U' S_{xy}\rangle_y
 =-\left\langle U' b E/(4D)\right\rangle_y .
$$
At zero time this is $1/24$, whereas $\kappa\langle (U')^2\rangle=1/48$. These rates refer to the averaged limiting equations. By continuity the integrated transfer dominates the viscous loss for a fixed positive time. The limiting wave energy is $\langle E\rangle/4$ in the same units, and its shear contribution is exactly the negative of that work. Thus the retained feedback has a genuine leading effect in the resolved energy budget despite the small absolute wave amplitude.

## 5. Size of the missing feedback

For the wave equation the extra mean-dependent interactions relative to the fixed shear are $m\cdot\nabla w$ and $w\cdot\nabla m$. For each of the two finite-$N$ systems, (3) bounds the first in $L^2$ by $\|m\|_2\|\nabla w\|_\infty$ and the second by $\|w\|_2\|\nabla m\|_\infty$, both $O(\delta^2 N^4)$. Even divided by $\delta$ they vanish at rate $O(N^{-2})$. This is why the mean response present in (5) does not yield a coupled limiting wave equation on this time interval.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013649/)

S. Gomé and A. Frishman, [Waves maintain large-scale 2D flows in rotating turbulence and cause their demise](https://arxiv.org/abs/2509.18323), for the wave-to-condensate mechanism and the quasilinear setting. Here a deterministic packet permits explicit error bounds and a calculation of the limiting work.
