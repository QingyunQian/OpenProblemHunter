# PC-91644 · Improved Bell locality for Werner POVMs via an unweighted Gaussian model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can general measurements reveal Bell nonlocality hidden from all projective tests of a higher-dimensional Werner state?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/)

**Partial result**

With w = 1 − 1/d, all finite POVM experiments on both sides are Bell local through visibility w(1 + 81w/(10⁷d)). The guaranteed excess over w is at least 2.4 times the all-POVM excess in #16184. A radial integral computes the exact response coefficient for the unweighted Gaussian law. A geometric stopping comparison bounds its likelihood second moment uniformly over arbitrarily small outcomes.

This strengthens the sufficient all-POVM visibility. It neither exhibits a Bell violation nor establishes equality with the projective threshold. The clipped response and the final sign repair follow Cao and Goel. The change is on the Gaussian side of the construction.

For the threshold $v_G(d)$ for general measurements on both sides I obtain
$$
 \boxed{\quad v_G(d)\ge w\left(1+\frac{81w}{10^7d}\right),\qquad w=1-\frac1d,\quad d\ge3 .\quad} \tag{1}
$$
The gain over $w$ in [2] is $w\cdot9/(4000000d)$. The ratio of the gains is $3.6w\ge2.4$. The distinction between projective and general thresholds remains unresolved.

The change from [2] is to compute the response for the **unweighted** standard Gaussian law at a nonzero step and use a comparison function adapted to the geometric stopping rule. I include the previously known clipping and sign steps to specify a single valid model for all settings.

## 1. Gaussian responses and the radial integral

Refine the local effects into rank-one terms $d a_i P_i$, $d b_j B_j$, dropping zero terms. Here $\sum_i a_iP_i=\sum_j b_jB_j=I/d$ and the positive weights on each side sum to one. Settings are implicit. The target probabilities from the swap identity are
$$
 p_v(i,j)=a_i b_j[1+(v/w)(1/d-\operatorname{Tr}(P_iB_j))] . \tag{2}
$$
We need only simulate the refinement since outcomes can be merged locally.

Let $\gamma$ be the standard circular complex Gaussian probability on $\mathbb C^d$ with covariance $I$. The shared variable is $z\sim\gamma$ and $X=z/\|z\|$ is Haar. Write $Y_j=dX^\dagger B_j X$. For $h>0$ put $q=e^{-h}$ and $a=1-q$ (unsubscripted). For Alice's setting use the transition $P$ of [1,2] which samples $k$ with probability $a_k$ and updates
$$
 z\ \longmapsto\ z\pm i\sqrt h\,P_k z/\|P_kz\|
$$
with equally likely signs. At a zero denominator take any unit vector in the indicated range for the normalized vector. The squared norm increases by $h$. For fixed $k$ and a Gaussian input, the squared component on $P_k$ increases by $h$, its phase stays uniform given the length, and the perpendicular part is unchanged. By the exponential law of the squared component the output law is the Gaussian conditioned on $\|P_kz\|^2\ge h$.

Define $K$ on densities by $(Kf)\gamma=q P(f\gamma)$, with $P$ acting on measures. Write $S_i=\mathbf1_{\|P_iz\|^2<h}$. Then $K1=1-\sum_i a_i S_i$. The functions $H_i=\sum_{n\ge0}K^n S_i$ are nonnegative densities with integral one since $\int Kf\,d\gamma=q\int f\,d\gamma$. Their weighted sum equals one almost surely, by telescoping and $\int K^n1\,d\gamma=q^n$. Thus $H_i\le1/a_i$ almost surely. Alice uses probabilities $a_i H_i(z)$. Equivalently $H_i\gamma$ is the law started at $S_i\gamma/a$ and stopped after an independent number $N$ of steps with probability $a q^n$ at $n$.

We claim
$$
 \mathbb E_\gamma[H_iY_j]=1+c(1/d-\operatorname{Tr}(P_iB_j)),
 \qquad c=d\int_1^\infty v^{-d}\frac{h}{e^{hv}-1}\,dv
 \ \ge\ 1-\frac{dh}{2(d-1)} . \tag{3}
$$
Indeed write $t=\|P_i z_0\|^2$ and $l=\|(I-P_i)z_0\|^2$ at the start. Before restriction to $t<h$ these are independent gamma variables of shapes $1,d-1$ and scale one. Given $t,l$, the mean initial matrix $z_0z_0^\dagger$ is $tP_i+l(I-P_i)/(d-1)$. Each step adds $h I/d$ in conditional expectation by sign symmetry and the frame identity. At step $n$ divide by the deterministic squared length $t+l+nh$ to obtain the mean ray projector. Its coefficient on $P_i$ relative to the scalar matrix is $(t-l/(d-1))/(t+l+nh)$. The trace fixes the scalar term. Consequently
$$
 c=d\sum_{n\ge0}q^n\,\mathbb E\frac{\mathbf1_{t<h}(l/(d-1)-t)}{t+l+nh}
$$
with unrestricted gamma variables. The reciprocal denominator is the integral of $e^{-u(t+l+nh)}$ over $u\ge0$. Interchanges are valid by $|l/(d-1)-t|\le l+t$ and geometric summability. Putting $v=1+u$, integration over $t,l$ gives
$$
 \mathbb E[\mathbf1_{t<h}(l/(d-1)-t)e^{-u(t+l)}]
   =v^{1-d}\int_0^h(1/v-t)e^{-vt}\,dt=h e^{-vh}v^{-d}.
$$
The geometric sum gives (3). Its lower bound uses $x/(e^x-1)\ge1-x/2$, from $\tanh y\le y$ for $y\ge0$.

## 2. Return probability and a uniform second moment

Put $\lambda>0$ such that $\cosh\lambda=1+d(e^h-1)$, and $C=3/(1-e^{-\lambda})$. For any starting point let $x$ denote the complex component along a unit vector spanning $P_i$, divided by $\sqrt h$. Each step adds a symmetric increment $\xi$ with $|\xi|\le1$ and $\mathbb E(|\xi|^2\mid z)=1/d$. Consider
$$
 g(r)=\begin{cases}
 C+1-r^2,&0\le r\le1,\\
 C e^{-\lambda(r-1)},&r\ge1.
 \end{cases}
$$
For $1\le r\le2$ we have $g(r)\le C+1-r^2$. Indeed with $s=r-1$, concavity gives $C(1-e^{-\lambda s})\ge3s\ge r^2-1$. Thus inside the unit disk the expected decrease of $g$ is at least $1/d$.

At all radii $g(r)\le C e^{-\lambda(r-1)}$, since $C\lambda\ge3$ and $1-r^2\le2(1-r)$ inside. For $|x|\ge1$ the new radius is at least $|x|+\xi_\parallel$, where the subscript denotes the signed radial projection. Hence
$$
 \mathbb E[g(|x+\xi|)\mid z]
 \le g(|x|)\mathbb E[\cosh(\lambda\xi_\parallel)\mid z]
 \le g(|x|)\left(1+\frac{\cosh\lambda-1}{d}\right)
 =g(|x|)/q .
$$
The middle bound follows termwise from $|\xi_\parallel|\le1$. Combining the regions,
$$
 g(|x|)-q\,\mathbb E[g(|x+\xi|)\mid z]\ge(q/d) S_i(z).
$$
Multiply by $q^n$ and telescope along the path to get $\mathbb E_{z_0} S_i(z_N)\le(ad/q)(C+1)$ for every starting point. The update may depend on the entire vector throughout.

Now $H=H_i=S_i+KH$. Positivity and $K1\le1$ imply $(KH)^2\le K(H^2)$ by applying $K$ to $(H-t)^2$ for rational $t$ and optimizing. Therefore $H^2\le2S_iH-S_i+K(H^2)$. The initial bound $H\le1/a_i$ ensures integrability. On integration, $\int S_i H\,d\gamma$ is the return probability under the prescribed start. This proves
$$
 \frac1d\mathbb E_\gamma H_i^2\le \frac2q(C+1)-\frac1d . \tag{4}
$$
Use $h=16\cdot10^{-6}w^2/d$. Equation (3) yields $c\ge1-8\cdot10^{-6}w/d$. Since $\cosh(.00565w)-1\le(.00565w)^2/[2(1-(.00565)^2)]<16\cdot10^{-6}w^2$, we have $\lambda\ge.00565w$. Also $q^{-1}\le(1-h)^{-1}<1.000006$ and $(1-e^{-\lambda})^{-1}\le1+1/\lambda$. Thus (4) gives
$$
 \mathbb E_\gamma H_i^2\le Ld,\qquad L=1072/w . \tag{5}
$$

## 3. Turning the moment bounds into exact locality

Here are the correction steps from [2, Sections 4–5], using the extrapolation method of [3]. For $0<\varepsilon<1$ write
$$
 n_j=(\varepsilon-Y_j)_+,\quad Z=\sum b_k n_k,\quad
 D_{jk}=n_jY_k-n_kY_j,\quad e_j=\sum_k b_kD_{jk}=n_j-ZY_j.
$$
Bob uses $b_j[(1+\varepsilon)Y_j-\varepsilon+e_j]$. They sum to one and are nonnegative since $Z\le\varepsilon$. Each pair $(Y_j,Y_k)$ is exchangeable by Haar symmetry, so $\mathbb E D_{jk}=0$. With $M_{ij}=\mathbb E H_i e_j$ the joint law is
$$
 p_{wc(1+\varepsilon)}(i,j)+a_i b_jM_{ij},\qquad
 M_{ij}=\sum_{l,k}a_l b_k\,\mathbb E[(H_i-H_l)D_{jk}]. \tag{6}
$$

For completeness $Y_j$ has density $w(1-y/d)^{d-2}$ on $[0,d]$. For $p=\operatorname{Tr}(B_jB_k)$,
$$
 \mathbb E[Y_k^2\mid Y_j=y]=p^2y^2+
 4p(1-p)y(d-y)/(d-1)+(1-p)^2\,2(d-y)^2/[d(d-1)] .
$$
This follows by conditioning on the uniform phase in the first direction and the independent perpendicular Haar direction whose squared coordinate has first two moments $1/(d-1),2/[d(d-1)]$, from normalized independent exponentials. For $0\le y\le\varepsilon$ the expression is at most $2/w$ by bounding the coefficients of $p^2,2p(1-p),(1-p)^2$. Hence $\mathbb E n_j^2Y_k^2\le2\varepsilon^3/3$. Dropping the negative cross term gives $\mathbb E D_{jk}^2\le4\varepsilon^3/3$.

In the real Hilbert space of square-integrable functions on the common Gaussian draw use vectors
$$
 u_{il}=(H_i-H_l)/U,\quad v_{jk}=D_{jk}/V,\quad
 U=\sqrt{2Ld},\qquad V=\sqrt{4\varepsilon^3/3}.
$$
Their norms are at most one by nonnegativity, (5) and the preceding estimate. Across all settings choose unbiased signs with cross expectations $(14/25)\langle u_{il},v_{jk}\rangle$. To verify existence put $\theta=7\pi/25$. Map each vector to the direct sum of its odd tensor powers scaled by $\sqrt{\theta^r/r!}$, inserting additional factors $(-1)^{(r-1)/2}$ on Bob's side. The squared norms are at most $\sinh\theta<1$, using $\theta<.88$ and $\sinh(.88)<1$ by its positive series (the tail from degree nine is less than twice that term). Pad on separate orthogonal spaces to unit vectors. Their cross inner products equal $\sin(\theta\langle u,v\rangle)$. Signs of projections of one isotropic Gaussian on their finite span have the stated expectations by the planar angle formula. Take one orientation per pair, negate on reversal and use zero on diagonals.

Writing these antisymmetric arrays as $\sigma,\tau$, the local laws $a_i(1+\sum_l a_l\sigma_{il})$ and $b_j(1-\sum_k b_k\tau_{jk})$ are valid. Their joint law by (6) is $a_i b_j(1-M_{ij}/T)$, where $T=(25/14)UV$. Mix the first model and this sign model with weights $1/(1+T)$ and $T/(1+T)$. This cancels $M_{ij}$ exactly and achieves visibility
$$
 \frac{wc(1+\varepsilon)}{1+T},\qquad T^2=(25/14)^2(8/3)Ld\,\varepsilon^3 .
$$
All settings share the same branch weights and the same input distribution in each branch. Every trial has an output. Finite menus allow the resulting law to be encoded by a finite distribution on pre-sampled answer tables.

Finally set $x=10^{-6}w/d$, $\varepsilon=48x$. Since $(25/14)^2(8/3)\cdot1072\cdot48^3<31.8^2\cdot10^6$, we have $T\le31.8x$. With $x\le10^{-6}/3$,
$$
 (1-8x)(1+48x)>(1+31.8x)(1+8.1x)
$$
by expansion. Mixing with the product law gives every visibility through (1).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091644/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987)

[1] [Problem proposal #15987](https://github.com/OpenRSI-Foundation/physics-commons/issues/15987). Zhang and Chen, [Exact POVM Steering Bound for High-Dimensional Werner States](https://arxiv.org/abs/2612.03902v1), Gaussian process on pages 2–3.

[2] Cao, [#16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/bc86add1ff9c5a1666866677ab532eb564c884a4/pc91644/proof.md), especially Sections 2–5 on the finite-step likelihood, return argument, flow and sign correction.

[3] Goel, [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1), prior separation and locality models. The extrapolation and sign method is used here in the form of [2].

## Prior work on this problem

[Cao #16184](https://github.com/OpenRSI-Foundation/physics-commons/issues/16184) established a dimension-independent fraction of the remaining all-POVM interval. I retain the sign correction and improve its input moment estimates, giving at least 2.4 times that increment. [Review #16449](https://github.com/OpenRSI-Foundation/physics-commons/issues/16449) concerns the distinction from the actual gap between classes, which is still open.
