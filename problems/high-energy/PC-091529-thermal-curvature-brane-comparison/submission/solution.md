# PC-91529 · A curvature susceptibility bound for dominant Gauss–Bonnet black branes with matter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the first thermal curvature coefficient nonnegative in four-dimensional CFTs with a screening gap?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091529/)

**Partial result**

I derive a radial decomposition and prove $c_1\ge c_1^{\rm bare}=\frac{L v_0^2}{16\pi G_5 T^2}(1/2-4\lambda)$ for a dominant regular brane under radial null energy, nondegenerate branch and tensor gradient conditions. Here $v_0=\pi L_0^2 T/L$ is the scalar-free horizon scale and $\lambda=\alpha/L_0^2\le1/8$. The integrated tensor gradient inequality controls the higher-curvature matter term.

Conditional on classical holography, a comparison saddle, source-free falloffs and the explicit radial stability conditions. This does not prove the sign for all four-dimensional CFTs or include all quantum and higher derivative corrections.

## 1. Assumptions and comparison

Use the five-dimensional Euclidean action
$$
 -\frac{1}{16\pi G_5}\left[
 \int\sqrt{g}\,(R+12/L_0^2+\tfrac{\alpha}2\,{\cal L}_{GB})
 + 2\int\sqrt{\gamma}\,(K+\alpha(J-2{\cal G}^{ab}K_{ab}))\right]+I_{\rm ct}+I_{\rm matter},
$$
with $\mathcal L_{GB}=R_{abcd}R^{abcd}-4R_{ab}R^{ab}+R^2$. The normal is outward, $\mathcal G$ is the induced Einstein tensor and $J$ is the cubic extrinsic term in the Dirichlet prescription. Only the intrinsic Einstein tensor in the surface action has explicit spatial-curvature dependence per unit spatial volume. Set $\lambda=\alpha/L_0^2$ and use the branch with $L^{-2}-\alpha L^{-4}=L_0^{-2}$ and $1-2\alpha/L^2>0$. This is a conditional comparison, without assuming that every formal coupling defines a unitary CFT.

Consider a smooth, nonextremal, static isotropic saddle
$$
 dq^2+U(q)^2d\tau^2+v(q)^2d\Sigma_k^2,\quad
 \tau\sim\tau+1/T,\quad \mathcal R_{\Sigma}=6k .
$$
Use $U/v\to1$ for unit boundary speed. At $k=0$ let $v$ increase from $v_h$ at the regular tip. Set
$$
 U=v\sqrt h,\qquad \dot v=U/N,\qquad f=h/N^2 ,
$$
where dot denotes $d/dq$ and prime below denotes $d/dv$. Thus $g_{vv}=1/(v^2 f)$, $N\to L$, $\dot U(0)=2\pi T$ and $\dot v(0)=0$. Assume a regular local spatial-curvature expansion at fixed sources and temperature on the branch selected by equilibrium, as motivated by the screening hypothesis.

Allow minimally coupled radial matter with no explicit dependence on $k$ in the reduced matter action at fixed radial profiles, and no curvature entropy correction. Source-free scalars with ordinary positive kinetic terms are an example. Require $N-L,h-1=o(v^{-2})$ with differentiable power falloffs and no matter curvature boundary term contributing at this order. Assume radial null energy, $1-2\alpha f>0$ outside the tip and, for $\alpha>0$, a nonnegative radial tensor gradient coefficient
$$
              1-2\alpha\,\frac{\dot U\dot v}{Uv}\ge0 .                  \tag{1}
$$
These are conditions on a planar solution. Finally assume the zero-matter AdS black brane is available at the same sources, with flat pressure no greater than that of the dominant phase. This is the only phase comparison used. For $\alpha\le0$ it is unnecessary for positivity alone.

**Claim.** At leading classical order, for $\lambda\le1/8$,
$$
 c_1\ \ge\ \frac{L v_h^2/2-4\pi T\alpha v_h}{16\pi G_5 T^2}
 \ \ge\ \frac{L v_0^2}{16\pi G_5 T^2}\left(\frac12-4\lambda\right),
 \qquad v_0=\pi L_0^2 T/L .                                         \tag{2}
$$
The reference background attains the final bound. The free energy density contains $c_1 T^2\mathcal R_\Sigma$ before multiplication by the period in the question.

## 2. The radial formula

At fixed period and boundary sources differentiate the on-shell action per unit coordinate spatial volume with respect to $6k$ at zero. Divide out the volume of $\Sigma_k$ before differentiation. The implicit changes of the radial fields do not contribute by stationarity. In the reduced radial problem the renormalized outer variation pairs with changes of sources, which vanish. At the smooth tip in proper distance $U=2\pi Tq+O(q^3)$ and $v=v_h+O(q^2)$, so changes of regular fields at fixed period have no singular boundary variation in the original action. Total derivatives in the **explicit** curvature derivative must still be retained.

The spatial sectional curvatures are $(k-\dot v^2)/v^2$. For a diagonal sectional tensor the Gauss–Bonnet scalar is eight times the sum of products over unordered disjoint pairs of coordinate planes. The complementary time-radial, time-spatial and radial-spatial curvatures are $-\ddot U/U,-\dot U\dot v/(Uv),-\ddot v/v$. Differentiating with respect to $6k$ and including the measure gives the radial integrand inside the bracket
$$
 Uv+\alpha\left[-2\frac{d^2(Uv)}{dq^2}+2\dot U\dot v\right].
$$
The outer $-2\alpha\,d(Uv)/dq$ cancels against the derivative of $-4\alpha\mathcal G^{ab}K_{ab}$. At the tip the total derivative leaves $4\pi T\alpha v_h$. There is no artificial inner surface term.

The remaining integrals become
$$
 \begin{aligned}
 \int Uv\,dq &= [v^2 N/2]_{v_h}^{v_c}-\tfrac12\int v^2\,dN,\\
 \int 2\dot U\dot v\,dq &=[v^2 h/N]_{v_h}^{v_c}+\int v^2 f\,dN .
 \end{aligned}
$$
The upper terms have only the vacuum power subtraction plus vanishing errors under the falloffs. The lower $h$ term is zero. A temperature-independent local curvature subtraction does not change the $T^2$ coefficient. With the Euclidean overall sign,
$$
 16\pi G_5 T^2 c_1
 =\frac12 v_h^2 N_h-4\pi T\alpha v_h+
       \int_{v_h}^\infty v^2\left(\tfrac12-\alpha f\right)dN .        \tag{3}
$$
The first term contains the horizon lapse $N_h$. It need not equal $L$.

## 3. Controlling the radial integral

For the gravitational field tensor the radial minus time mixed component equals
$$
 3(1-2\alpha f)\left(\frac{\dot U\dot v}{Uv}-\frac{\ddot v}v\right)
 =3(1-2\alpha f)\frac{\dot v^2}{v}\frac{N'}N .
$$
The radial null energy condition gives $dN\ge0$. The identity follows by forming each diagonal Lovelock equation from minus one half the scalar curvature polynomial on the complementary indices, with the cosmological term canceling. In the same prescription varying radial sectional curvatures in two spatial directions with opposite signs for a traceless tensor mode multiplies the Einstein radial principal term by $1+2\alpha K_{\tau z}$, with $z$ the third spatial direction. This gives (1). The symbolic script checks both identities.

For nonpositive $\alpha$, $v^2(1/2-\alpha f)\ge v_h^2/2$ immediately. For positive $\alpha$ multiply (1) by $v N^2$. It gives
$$
               \alpha (v^2 h)'\le vN^2 .
$$
Integrate and use monotonicity of $N$ to obtain
$$
 \alpha v^2 h(v)\le\int_{v_h}^v wN(w)^2\,dw
       \le\tfrac12(v^2-v_h^2)N(v)^2 .
$$
This gives the same pointwise lower bound for the integrand. Thus the integral in (3) contributes at least $v_h^2(L-N_h)/2$, proving the first inequality of (2).

## 4. Dominance and a normalization check

On the reference brane $N=L$ and $f-\alpha f^2=(1-v_0^4/v^4)/L_0^2$, hence $T=L v_0/(\pi L_0^2)$. On either planar branch the area law gives $s=v_h^3/(4G_5)$ since the intrinsic horizon curvature vanishes. Conformal scaling and zero sources give pressure $Ts/4$ after vacuum subtraction. Thus dominance gives $v_h\ge v_0$. The quadratic $Lv^2/2-4\pi T\alpha v$ is increasing on that range for $\lambda\le1/8$ since its initial derivative is $Lv_0(1-4\lambda)$. This proves (2).

Independently, the vacuum curved family uses $f-k/v^2$ in the gravitational polynomial. Its mass parameter, temperature and Wald entropy density are
$$
 M=v_h^4/L_0^2+k v_h^2+\alpha k^2,\quad
 T=\frac{L(4v_h/L_0^2+2k/v_h)}{4\pi(1+2\alpha k/v_h^2)},\quad
 s=\frac{v_h^3+6\alpha k v_h}{4G_5}.
$$
The curvature factor in the entropy is $1+\alpha\mathcal R_{\rm horizon}$ from the binormal derivative of the curvature polynomial. At fixed $T$ one finds $\partial_k s|_0=-3v_0(L_0^2-8\alpha)/(8G_5)$, exactly $-\partial_T(6 c_1^{\rm bare} T^2)$. This checks the horizon total derivative sign. The comparison leaves nonholographic CFTs, more general interactions and phases outside the stated assumptions open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091529/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15293)

* [Allameh and Shaghoulian](https://arxiv.org/pdf/2402.13337) and [Parmentier and Bobev](https://arxiv.org/pdf/2606.30716) on the sign question.
* [Non-conformal holographic fluids](https://arxiv.org/pdf/1610.01081) and [Hydrodynamical transports in generic AdS Gauss-Bonnet-scalar gravity](https://arxiv.org/pdf/2507.13184) for related transport and matter frameworks.
* [Brihaye and Radu](https://orbi.umons.ac.be/bitstream/20.500.12907/12738/1/brihaye_2009_6_journal.pdf), §2 for the Gauss–Bonnet Dirichlet surface term, with cosmological sign and coupling conventions adjusted here.
* [Viscosity Bound and Causality Violation](https://arxiv.org/abs/0802.3318) for constraints on admissible couplings. [Compactified holographic conformal order](https://arxiv.org/abs/2107.05086) for thermal saddles with scalar hair.
