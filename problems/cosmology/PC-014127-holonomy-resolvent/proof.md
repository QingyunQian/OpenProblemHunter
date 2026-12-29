# A finite holonomy recursion for the covariant bounce

**Yes, in a regulated hybrid loop quantization at effective order.** The regulator is a geometric sum in the holonomy sine squared. It requires correlated modifications of the scalar gradient and the gravitational derivative Hessian to maintain the bracket. The construction below gives the coefficients where defined and a semiclassical bracket uniform across both zeros of the cosine. It is engineered for existence. It makes no uniqueness claim and does not assert exact quantum closure at finite Planck constant or regular dynamics of all perturbations through a pole.

## 1. Variables and constraint symbols

Use $8\pi G=1$, positive triad and a unit comoving torus. Put
$$
 a=\sqrt{\Delta},\quad x=a\bar k/\sqrt p,\quad v=p^{3/2},\quad
 \{x,v\}=a/2,\quad \{\phi,P\}=1 .
$$
Here $p=\bar p$, $\lambda=a/\sqrt p$, as in [improved dynamics](https://arxiv.org/abs/gr-qc/0607039). Define
$$
 c=\cos(2x),\quad G=\sin^2 x/a^2,\quad
 C=-3vG+P^2/(2v),\qquad A=3G+P^2/(2v^2).
$$
Take canonical zero-average perturbations $Z=(H,\Pi,\varphi,\rho)$, relative spatial metric and its conjugate momentum, scalar and scalar momentum. Use symmetric matrix pairing $X:Y=\operatorname{tr}(XY)$ and bracket matrix $JZ=(\Pi,-H,\rho,-\varphi)$. Suppress opposite Fourier mode pairings. For wave vector $\xi\ne0$ define
$$
 Q=|\xi|^2I-\xi\otimes\xi,\qquad T(H)=H-\tfrac12 I\operatorname{tr}H,
$$
$$
 \mathcal F(H)=-|\xi|^2H+\xi\otimes(H\xi)+(H\xi)\otimes\xi
       -(\xi\otimes\xi)\operatorname{tr}H
       +I(|\xi|^2\operatorname{tr}H-\xi\cdot H\xi).
$$
Then $\mathcal F(I)=Q$, $\mathcal F(S)=0$ for shift strain $S_{ij}=i\xi_{(i}M_{j)}$. The shift generator is
$$
             D(S)=2\Pi:S-P(\operatorname{tr}S)\varphi .
$$
For ADM metric and momentum $pI+h,rI+\pi$, $r=-\bar k$, use $H=h/p$, $\Pi=p\pi+rT(h)$ to first order. The spatial Lie derivative generator gives the displayed shift. To make the split canonical through quadratic order take the old background $p,r$ equal to the new values plus, respectively, $\int p H:T(H)/6$ and $\int[-\Pi:H/(3p)+rH:T(H)/6]$. Substitution into $3r\,dp+\int\pi:dh$ gives the canonical one-form up to an exact differential to this order. Using the metric quotient solves internal rotations, or add frame angles with vanishing conjugate momenta.

For any polynomial $f=f(c)$ let $\omega=c f$. For a perturbed lapse the linear Hamiltonian density is
$$
 L= h_0\operatorname{tr} H+e Q:H+b\operatorname{tr}\Pi+d\rho,
$$
$$
 h_0=(C-Pd)/2,\quad e=-\sqrt p\, f/2,\quad b=\sin(2x)/a,\quad d=P/v.
$$
For homogeneous lapse one the constraint is $C+H_2$, with each quadratic mode contributing
$$
 2 H_2 = g\,\Pi:T(\Pi)+U H:\mathcal F(H)
        +\frac{1}{v}(\rho-\tfrac P2\operatorname{tr}H)^2
        +\sqrt p\,\omega|\xi|^2\varphi^2,
$$
$$
       g=4c/v,\qquad U=-\sqrt p\left(\frac f4+\frac{a^2 A}2 f'(c)\right).
                                                               \tag{1}
$$
The multiplier of the classical quadratic momentum term is $c$, and that of the linear spatial curvature term is $f$. At $c=f=1$ their coefficients are $4/v,-\sqrt p/2$. In symmetric frame gauge $\delta E=p[(\operatorname{tr}H)I-H]/2$, so the latter term is $f\,\xi_i\xi_j\delta E^{ij}/\sqrt p$. The linear canonical transformation shifts the momentum by coordinate terms and its background completion adds no term quadratic in $\Pi$. Thus the ratios retain the roles of $K^{(2)}_1$ and $K^{(1)}_3$ in [Bojowald, Díaz and Duque, §§2, 4](https://arxiv.org/pdf/2507.08116). The targets are the two named coefficients, homogeneous Hamiltonian and bracket. They do not determine every other coupling uniquely.

## 2. Off-shell closure at finite polynomial order

Count each nonzero-mode field, inhomogeneous lapse and shift as first order and retain total degree at most two. The check includes every polarization. Denote the Hessian of $H_2$ by $M$, the column of $L$ by $\ell$, the column of $D(S)$ by $D_S$, and put
$$
 \mathcal B z=\{C,z\}=\tfrac a2(C_x z_v-C_v z_x)
$$
for coefficients independent of the scalar coordinate. The opposite-mode products are
$$
 \ell^t J D_S=(2h_0+Pd)\operatorname{tr} S=C\operatorname{tr} S,
 \qquad \ell^t J\ell=0,\qquad D_{S'}^tJD_S=0.
$$
The first uses $Q:S=0$. The homogeneous Hamiltonian against $D_S$ gives zero since $JD_S=(2S,0,0,P\operatorname{tr}S)$ is killed by $M$ and $\mathcal B P=0$. Finally
$$
             M J\ell+\mathcal B\ell
                       =\frac{\omega}{p}D_{-\xi\otimes\xi}.             \tag{2}
$$
For the $H$ component the two coefficients vanish by
$$
 \mathcal B h_0+3bP^2/(4v)=0,\qquad b U+\mathcal B e=0 .
$$
In particular $\mathcal B x=a A/2$, $\mathcal B v=-3vb/2$ explain the derivative counterterm in (1). The $\Pi$ component follows from $\mathcal B b+g h_0/2=0$, $g e=-2\omega/p$ and $T(Q)=-\xi\otimes\xi$. The scalar components use $\mathcal B d=3bP/(2v)$ and $\sqrt p\,\omega d=P\omega/p$. Hence the bracket of two lapse constraints is the spatial generator with shift
$$
 \frac{\omega}{p}\delta^{ij}(\bar N_1\partial_j n_2-\bar N_2\partial_j n_1)
                                                               \tag{3}
$$
through this order, writing $N_i=\bar N_i+n_i$. The check requires no division by $b$ and no use of $C=0$.

## 3. A loop regulator and ordering

Use one circle sector $\ell^2(\mathbb Z)\simeq L^2(S^1,dx)$ of a polymer volume lattice with basis $e^{imx}/\sqrt{2\pi}$. Holonomy $e^{ix}$ shifts $m$ by one and $\hat v=-i\hbar(a/2)\partial_x$ has eigenvalues $\hbar a m/2$. There is no operator for an unwrapped $x$. The basic cosine is the average of shifts by $\pm 2$. Iterate the inverse equation $f_{j+1}=c+(1-c^2) f_j$ from zero. This gives finite shift polynomials
$$
          f_j=c\sum_{k=0}^{j-1}(1-c^2)^k,\qquad
           \omega_j=c f_j=1-(1-c^2)^j .                             \tag{4}
$$
Use these throughout §1. Even the $f'_j$ term is a polynomial in shifts at every finite step. On the dense maximal multiplication domain of $1/c$, $f_j(\hat c)\psi\to\psi/c$ in norm by domination and $\omega_j(\hat c)\to I$ strongly on the entire sector. The limit inverse is self-adjoint and unbounded. A single finite polynomial could not have this reciprocal symbol.

First retain finitely many nonzero Fourier modes in real sine and cosine pairs. Use Schrödinger quantization for those canonical pairs and the massless scalar zero mode. Order all quadratic perturbation monomials symmetrically. For every coefficient Fourier monomial $e^{imx}B(v,P)$ use the volume midpoint rule
$$
              |n\rangle\longmapsto |n+m\rangle\,
                       B\big(\hbar a(n+m/2)/2,\hat P\big).
$$
Extend each volume function to signed volume by reflection and give it value zero at zero when singular. This is immaterial on compact subsets of positive volumes in the limit below. Finite volume sequences tensored with Schwartz functions form a common invariant domain, and the real constraints are symmetric there. This specifies a hybrid quantization using finite sums of holonomies and spectral functions of flux. The perturbation Fourier cut is harmless in (2) because the contractions are diagonal in pairs of opposite modes. Remove it after the limit, first on trigonometric data and then by continuity on smooth data.

## 4. The quantum bracket at a cosine zero

Use fixed units with $\hbar$ dimensionless and set $j=\lceil\log(1/\hbar)\rceil$, $\epsilon=j^{-1/4}$. In the circle sector take packets
$$
 \epsilon^{-1/2}\chi((x-x_*)/\epsilon)
                   \exp[i\,2v_*(x-x_*)/(\hbar a)]
$$
in a short local chart around $x_*$ with normalized $\chi\in C_c^\infty(-1,1)$. Truncate their volume components to $|v-v_*|<v_*/4$ and renormalize. Take ordinary Gaussian coherent packets of width $\sqrt\hbar$ for the other pairs. Centers range over compact sets with $v_*>0$. The state widths in $x,v$ tend to zero. The truncation makes an $O(\hbar^m)$ norm error for every fixed $m$ by integration by parts, uniformly there, also after polynomial volume weights. In particular all the states used are in the common domain.

At each finite mode cut take the expectation of the commutator divided by $i\hbar$ and retain total degree through two in perturbation centers and smearings. This gives the expectation of the bracket symbols of §2 up to an error tending uniformly to zero. The details matter with a growing number of shifts.

* The sums of absolute Fourier coefficients of $c,\sin(2x),1-c^2=\sin^2(2x)$ are one. Formula (4) gives polynomial bounds in $j$ on those sums for $f_j,f'_j,\omega_j$, including any fixed number of $x$ derivatives. Shift lengths are $O(j)$. The same polynomial bounds hold with any fixed volume derivatives on the slightly enlarged packet band.
* Multiplying two midpoint quantizations amounts, in the total shift $m+n$, to evaluating the first coefficient at the total midpoint plus $\hbar a n/4$ and the second at that midpoint minus $\hbar a m/4$. Reversing the order reverses the increments. Taylor expansion gives the background Poisson bracket after division by $i\hbar$, with remainder bounded by $O(\hbar\,\mathrm{poly}(j))$ in packet matrix elements by the absolute-sum estimates. No inverse volume is sampled near zero. The scalar momentum commutes with all coefficients. For the remaining pairs commute symmetric monomials by the canonical commutation relations. Single contractions yield the perturbation Poisson bracket, and terms with two or more contractions after division have the same vanishing error bound. Replacing a symmetrized moment by the product of centers costs $O(\hbar)$ times polynomial factors. Thus higher-degree terms cannot feed an unsuppressed lower-degree anomaly. Degree here means Taylor degree in the indicated amplitudes after contractions.
* Replacing midpoint volume by $v_*$ in these symbols costs $O((\hbar/\epsilon+\hbar j)\,\mathrm{poly}(j))$ by the momentum width and shift length. What remains is convolution in $x$ with the packet density. On closed sets away from $c=0$ all relevant coefficients and derivatives converge locally uniformly to those for $f=1/c$. Therefore the constraints have the required effective coefficients there.

For (3) that last convolution has a stronger limit. The nonnegative defect in (4) has integral $2\pi\binom{2j}{j}4^{-j}=O(j^{-1/2})$ over the circle. The density is bounded by $C/\epsilon$, so the defect in its average is $O(j^{-1/4})$ **uniformly in $x_*$**, including $c(x_*)=0$. Even the squared defect is bounded by the defect. The coefficient of the spatial generator in the quantum bracket therefore tends to $1/p_*$ everywhere. This uses the commutator before taking limits of individual coefficients. Multiplying separate expectations of the two factors would not reproduce it. A packet much narrower than the regulator dip would give a different prescription. The divergent inverse has no finite classical value at the zero and none is assigned.

## 5. Background consequence

In proper time $\dot v/v=3\sin(2x)/(2a)$ and the constraint gives $\rho_{\rm bg}=P^2/(2v^2)=3\sin^2 x/a^2$. With the inverse metric derived above the scale factor is $v^{1/3}$, hence
$$
 {\cal H}^2=\frac{\rho_{\rm bg}}{3}
                    (1-a^2\rho_{\rm bg}/3).
$$
For $P\ne0$, $\dot x=-a A/2$ is nonzero at $\sin^2 x=1$, where $v$ has a positive minimum. This recovers the regular background bounce. Singular perturbation coefficients remain a distinct dynamical issue, as in the [target model](https://arxiv.org/pdf/2507.08116). For the wider perturbation framework see [the kinematics paper](https://arxiv.org/pdf/2507.14358).
