# Sign of the scalar deformation in the effective constraint algebra

**The high-density sign is not fixed by closure.** I give the general coefficient conditions in a matrix basis, then solve them on a local branch with the usual gravitational curvature and scalar gradient operators. This yields an arbitrary function of a rescaled curvature variable, coupled to a freely chosen inverse-volume function by the rescaling itself. Even at a regular maximum of the weighted holonomy square the sign of the gradient counterterm matters. Two examples below have identical background evolution and opposite signs at the bounce.

I use the standard order counting for linear scalar, vector and tensor perturbations. The lapse perturbation, shift and internal rotation smearing have order one, as do the inhomogeneous canonical fields. Keep total order through two, with homogeneous lapse of order zero. The target is the deformed hypersurface-deformation algebra of the question with undeformed spatial diffeomorphisms and internal rotations. The result concerns the effective algebra, independently of its spacetime interpretation.

## 1. Variables and general cancellation conditions

Set $8\pi G=1$ and normalize the comoving cell volume to one. Use canonical metric variables on the internal rotation quotient. Write the metric and its momentum density as $pI+h$ and $rI+\pi$, respectively, $p>0$, and the scalar and its momentum density as $\phi+\varphi$ and $P+\rho$. Here $r$ is minus the usual homogeneous extrinsic curvature variable, up to the conventional constant rescaling of $c$. The perturbations have zero mean. The background brackets are $\{p,r\}=1/3$, $\{\phi,P\}=1$. On nonzero modes the perturbation brackets have the canonical matrix $J$ for
$$
                 Z=(h,\pi,\varphi,\rho),\qquad
           JZ=(\pi,-h,\rho,-\varphi),
$$
using symmetric tensors with Frobenius pairing. Torus Fourier modes are convenient, or use the same polynomial identities in continuous wave vector.

This use of the rotation quotient loses no Gauss conditions. Locally at a nonsingular triad one can use the metric and the three frame angles as configuration coordinates by polar decomposition, with the conjugate momenta from their cotangent lift. The three rotation constraints are an invertible combination of the frame momenta. Rotation-invariant metric constraints lift independently of the angle pair. An ordinary spatial diffeomorphism lift can differ by frame momentum terms, which are Gauss constraints. Conversely one can check explicitly the Gauss rows before quotienting, as described below. The scalar Hamiltonian coefficient conditions are given modulo adding Gauss terms.

Take as background Hamiltonian
$$
 C=-3\sqrt p\,W(r,p)+\nu(r,p)\frac{P^2}{2p^{3/2}}+p^{3/2}V(\phi),
 \qquad W=\gamma(r,p)\,g(r,p)^2 .                                 \tag{1}
$$
Both inverse factors and the holonomy are initially arbitrary. Denote $a_0=C_p/3$, $b_0=C_r/3$, $c_0=C_\phi$, and $\mathcal B u=\{C,u\}_{\rm bg}$. Thus
$$
               \mathcal B=a_0\partial_r-b_0\partial_p+
                       c_0\partial_P-C_P\partial_\phi .
$$
Let the homogeneous-lapse constraint be $C+\frac12\sum_{k\ne0} Z_{-k}^t A(k)Z_k$ and the inhomogeneous lapse mode have linear column $\ell(k)$ paired with $Z_{-k}$. All coefficients are **total** coefficients after adding counterterms. This includes arbitrary inverse corrections multiplying lower orders when expanded, as these merely contribute to the same linear and quadratic coefficients. Require $A(-k)^t=A(k)$ and reality. For a shift $M$ of wave vector $k$ put $S_{ij}=ik_{(i}M_{j)}$, $s=\operatorname{tr}S$. The shift column is
$$
 D(S)=\big(r(2S-sI),\,2pS,\,-Ps,\,0\big),                          \tag{2}
$$
obtained by integrating the canonical spatial Lie derivative generator by parts. No transverse or traceless modes have been discarded.

Here is a compact set of **all** anomaly equations for arbitrary background-dependent counterterm symbols. They are algebraic in $A$, first-order in the linear columns and background Hamiltonian. For every nonzero $k$ require
$$
\begin{aligned}
 \ell(-k)^tJ\ell(k)&=0,\qquad D(S_-)^tJD(S)=0,\\
 \ell(-k)^tJD(S)&=Cs,\\
 A(k)JD(S)&=-\mathcal B D(S),\\
 T(k):=A(k)J\ell(k)+\mathcal B\ell(k)
     &=\frac{\Omega}{p}D(-k\otimes k).                              \tag{3}
\end{aligned}
$$
Here $S_-$ is any opposite-wave shift. With explicit frame variables add Gauss columns to the list. Their symplectic products with all linear columns vanish at this order, and their homogeneous-lapse rows obey $AJG=-\mathcal B G$ for the commuting lift. In the angle basis these are just zero rows on the lifted Hamiltonian. A change back to the rotation generators restores the usual rotation structure functions modulo Gauss.

To verify completeness, opposite inhomogeneous smearings have at this order only the perturbation bracket of their linear forms. The lapse–shift bracket is $-\int C M^i\partial_i n=\int C n\,\partial_i M^i$. The other two such brackets vanish at this order. Bracketing the homogeneous-lapse constraint with a linear form $L^tZ$ gives column $AJL+\mathcal B L$. The shift right side is zero, while the lapse right side is the shift generated by $(\Omega/p)\partial^i n$. All remaining brackets either vanish by antisymmetry or have higher total degree. This proves necessity and sufficiency. In particular, if one uses further derivative counterterms, (3) can be applied by equating polynomial coefficients in $k$ without introducing additional freedoms in the right side. In general the deformation function itself is
$$
                   \Omega=-\frac{\operatorname{tr} T_\pi(k)}
                                      {2|k|^2},                    \tag{4}
$$
with independence of $k$ and the full column equation in (3) required. This system avoids dividing by a holonomy derivative at a bounce.

## 2. Component form for the local two-derivative operators

For clarity use $\xi$ for the wave vector below, $Q=|\xi|^2I-\xi\otimes\xi$ and
$$
 \ell=(aI+eQ,bI,c,d).
$$
Use the following self-adjoint symbol with arbitrary scalar coefficients. Write $I\operatorname{tr}$ for the map $h\mapsto I\operatorname{tr}h$, and $\mathrm{id}$ for the identity on symmetric tensors.
$$
 A=\begin{pmatrix}
 A_1\mathrm{id}+B_1 I\operatorname{tr}+u\mathcal F&
 j\mathrm{id}+k I\operatorname{tr}& E I& F I\\
 j\mathrm{id}+k I\operatorname{tr}&g_2\mathrm{id}+h_2 I\operatorname{tr}&I_1 I&J_1 I\\
 E\operatorname{tr}&I_1\operatorname{tr}&K+L|\xi|^2&M\\
 F\operatorname{tr}&J_1\operatorname{tr}&M&N
 \end{pmatrix}.
$$
The spatial curvature Hessian operator, normalized by $\mathcal F(I)=Q$, is
$$
 \mathcal F(h)=-|\xi|^2h+\xi\otimes(h\xi)+(h\xi)\otimes\xi
       -(\xi\otimes\xi)\operatorname{tr}h
       +I(|\xi|^2\operatorname{tr}h-\xi\cdot h\xi).
$$
In particular $\mathcal F(S)=0$ for shift strains. The following is the full list from (3) in this basis. Products such as $P F$ are ordinary products. From the shift rows,
$$
\begin{aligned}
 2pa+rb+Pd&=C,\\
 2pA_1-2rj&=-2a_0,& 2pB_1+r(j+k)+PF&=a_0,\\
 2pj-2rg_2&=2b_0,& 2pk+r(g_2+h_2)+P J_1&=0,\\
 2pE+rI_1+PM&=c_0,&2pF+rJ_1+PN&=0 .                           \tag{5}
\end{aligned}
$$
From the spatial derivative part of the lapse row,
$$
\begin{aligned}
 bu-ej+\mathcal B e&=2\Omega r/p,& -2ek&=-\Omega r/p,\\
 e g_2&=-2\Omega,&e(g_2+2h_2)&=0,\\
 Ld-2eI_1&=\Omega P/p,& eJ_1&=0.                              \tag{6}
\end{aligned}
$$
From its constant part,
$$
\begin{aligned}
 b(A_1+3B_1)-a(j+3k)+dE-cF+\mathcal B a&=0,\\
 b(j+3k)-a(g_2+3h_2)+dI_1-cJ_1+\mathcal B b&=0,\\
 3bE-3aI_1+dK-cM+\mathcal B c&=0,\\
 3bF-3aJ_1+dM-cN+\mathcal B d&=0 .                            \tag{7}
\end{aligned}
$$
The self-products in (3) vanish identically here. Equations (5)–(7) follow by multiplying the columns, using $Q:S=0$ and $\operatorname{tr}Q=2|\xi|^2$. They keep even potentially singular branches in the system. In particular $\Omega=-e g_2/2$ also at a zero of either coefficient.

## 3. Integrating a joint branch

Take regular functions on a background interval. In the branch below there are no momentum–matter mixed terms of type $I_1,J_1$, and $M=0$. Use a matter inverse factor $\nu(p)$ and define
$$
    \sigma=\nu-\tfrac{p}{3}\nu',\qquad
    w=\frac{\sigma-\tfrac23 p\sigma'}{\sigma^2}.                   \tag{8}
$$
Assume $\sigma w\ne0$. Choose any smooth $f(p)$, and set
$$
\begin{gathered}
 W=p\,\mathcal G\left(\frac r{\sqrt p\,w}\right),\quad
 e=-\frac{f}{2\sqrt p},\quad b=w b_0,\quad
 d=\frac{\sigma P}{p^{3/2}},\quad c=c_0/\sigma,\quad
 a=(C-rb-Pd)/(2p),\\
 g_2=-2w\partial_r b_0,\quad h_2=-g_2/2,\quad
 j=(b_0+r g_2)/p,\quad k=-r g_2/(4p),\\
 N=\sigma^2/p^{3/2},\quad F=-PN/(2p),\quad E=c_0/(2p),\quad
 K=\nu p^{3/2}V''/\sigma^2,\quad I_1=J_1=M=0,\\
 A_1=(rj-a_0)/p,\qquad B_1=(a_0-r(j+k)-PF)/(2p),\\
 u=(e/p+e')/w,\qquad L=\Omega\sqrt p/\sigma .
\end{gathered}                                                     \tag{9}
$$
Then
$$
 \boxed{\displaystyle \Omega=\frac{w f}{2}\,\partial_r^2 W
                  =\frac{f}{2w}\,\mathcal G''\left(\frac r{\sqrt p\,w}\right).} \tag{10}
$$
Primes act on the displayed single variable of each function. The profile $\mathcal G$ is arbitrary, with the usual low-curvature behavior $\mathcal G(x)\sim x^2$ for the classical limit. To realize (1) with a positive gravitational inverse factor $\gamma$ one may take $\mathcal G=G^2$ and $g=\sqrt{p/\gamma}\,G(r/(\sqrt p w))$. The split into bare holonomy and multiplicative gravitational inverse factor is redundant when all perturbative coefficients have counterterms. Equations (9) give total coefficients, so the counterterm for any chosen bare expansion is the displayed coefficient minus its bare value, in the same canonical coordinates. The limit $\nu=f=\gamma=1$, $G(x)=x$ gives the ADM scalar constraints, including $e=-1/(2\sqrt p)$ and $u=-1/(4p^{3/2})$.

Here is a derivation and check. Start with $b=w(p)b_0$, $d=\sigma(p)P/p^{3/2}$, $c=\lambda(p)c_0$ and $N=n(p)/p^{3/2}$. Equations (5) and (6) fix the indicated metric coefficients and gradients once $g_2$ is known, choosing $h_2=-g_2/2$ by continuation. In the last two equations of (7), comparing the $V',V''$ and $P$ terms for arbitrary potential gives
$$
 \lambda n=\sigma,\quad
 w n=\sigma-\tfrac23p\sigma',\quad
 w=\lambda+\tfrac23p\lambda',\quad K=\nu\lambda p^{3/2}V''/\sigma .
$$
Thus $(\lambda\sigma)'=0$, and the classical normalization gives $\lambda=1/\sigma$. The second row of (7) becomes
$$
 \frac{g_2(C-Pd)}{4p}
  + (w/p-w') b_0^2+w(a_0\partial_r b_0-b_0\partial_p b_0)=0 .
$$
The coefficient of $V$ gives $g_2=-2w\partial_r b_0$ and that of $P^2$ gives (8) on the regular branch, both extended continuously. The remaining equation is
$$
  -(W-pW_p)W_{rr}+(\tfrac12-pw'/w)W_r^2-p W_r W_{pr}=0 .         \tag{11}
$$
Away from $W_r=0$ this is
$$
             \partial_r[(W-pW_p)/W_r]=\tfrac12+pw'/w .
$$
Taking the integration offset zero (the centered even branch, for example near a classical zero) gives the characteristic variable $r/(\sqrt p\,w)$ and (9). Direct substitution verifies the undivided (11) at all extrema. The first row of (7) follows by contraction with the shift generator. Indeed, if $R=A J\ell+\mathcal B\ell-(\Omega/p)D(-\xi\otimes\xi)$, symmetry and the shift row give
$$
 (JD(S))^t R=\mathcal B\big(\ell^t J D(S)\big)
                      =\mathcal B(Cs)=0 .
$$
Once the other rows vanish the remaining $h$ component is a multiple of $I$, paired here with $2pS$ of arbitrary trace, hence zero. The calculation requires no division by $b$. The symbolic check verifies the rows individually.

The integrated branch is a family of solutions. The necessary and sufficient conditions for unrestricted background coefficients are (3), or (5)–(7) for the displayed local operators. An integrated classification of other branches, for example after setting the potential identically to zero from the start, is not needed for deciding sign.

## 4. Opposite signs on an identical bouncing background

For a concrete nonsinusoidal example take
$$
 \nu=1+\eta/p,\quad \eta>0,\qquad
 \mathcal G(x)=\sin^2 x\, (1+\alpha\sin^2 x),\qquad \alpha>0 .
$$
Here $\sigma=1+4\eta/(3p)$ and $w>0$. These choices have a nontrivial inverse-volume correction, and a positive gravitational inverse factor such as $\gamma=1+\eta/p$ may also be used. Along a massless scalar solution with $P=P_*\ne0$, the constraint gives
$$
          \mathcal G(x)=\nu(p)P_*^2/(6p^3),\qquad
                         x=r/(\sqrt p\,w(p)).
$$
The right side strictly decreases from infinity to zero. The branch $0<x<\pi$ has a unique minimum $p_b$ at $x=\pi/2$, with maximum corrected kinetic density $3(1+\alpha)$. It really crosses this point. The bracket $\{p,x\}=1/(3\sqrt p\,w)$ is regular, and at fixed $x$ the derivative of $C=p^{3/2}[-3\mathcal G(x)+\nu P_*^2/(2p^3)]$ with respect to $p$ is strictly negative on the constraint surface. Hence $x$ increases through the maximum at positive lapse. The minimum is nondegenerate.

At $f=1$, $\mathcal G''(\pi/2)=-2(1+2\alpha)$ gives $\Omega<0$ near the bounce. For a second choice, fix a constant $P_*>0$ once when defining the function, and consider the orbit of that momentum. Define $y(p)$ by
$$
              y+\alpha y^2=\nu(p)P_*^2/(6p^3),\qquad y\ge0.
$$
Take $f(p)=1+(6\alpha-2)y(p)-8\alpha y(p)^2$. This is a function of the triad alone, tending to one at large $p$. On the selected orbit $y=\sin^2 x$, so $f=\mathcal G''(x)/2$ by differentiation. Thus
$$
                        \Omega=\frac{(\mathcal G''(x))^2}{4w}
$$
is nonnegative throughout and strictly positive through the bounce. There are isolated zeros on the way in and out. No coefficient in (9) divides by $f$ or $\mathcal G''$, and closure holds off shell even away from the selected orbit. The tuning need not eliminate a negative interval on every orbit of the same theory.

Consequently the sign is undetermined by the algebra alone. If one imposes the extra sign condition $wf>0$ then an ordinary nondegenerate maximum of $W$ indeed gives a negative deformation. The calculation neither enforces such a sign condition nor implies strict hyperbolicity at a zero.

## 5. A tensor obstruction on this branch

For the transverse traceless part $\mathcal F(h)=-|\xi|^2h$. The kinetic Hessian is $g_2$ and the gradient Hessian is $-u|\xi|^2$. Hamilton's two first-order equations with conformal lapse $\sqrt p$ therefore give the squared characteristic speed
$$
 c_T^2=-p g_2 u=\frac{\mathcal G''(x)}{2w^2}\,(f+2pf').
$$
The $j$ mixing contains no derivatives and drops out of this principal symbol. This is also the product-of-coefficients test in the tensor discussion of [Cailleteau, Linsefors and Barrau, Sec. VI](https://arxiv.org/pdf/1307.5238#page=18). Where $f\ne0$ it equals $\Omega(f+2pf')/(fw)$. The first expression extends across zeros without division. For comparison the scalar field gradient and momentum product in this basis is $pNL=\sigma\Omega$. This last sign test concerns the field block only.

At the tuned bounce $y=1$, put $b=\eta/(p+\eta)$. Implicit differentiation yields $p y'=-(3+b)(1+\alpha)/(1+2\alpha)$. Thus
$$
 (1+2\alpha)(f+2pf')=-(1+2\alpha)^2+
 2(10\alpha+2)(3+b)(1+\alpha)>0.
$$
Even at $b=0$ the right side expands to $11+68\alpha+56\alpha^2$. Since $\mathcal G''<0$, the tensor equation is elliptic there despite positive $\Omega$. No signature inference for all modes follows from the tuned example.

There is a stronger restriction on the entire connected high-density interval of this orbit. Let $p_b$ be the bounce and $p_0$ the first larger triad where $\mathcal G''$ changes from negative to positive. Such a simple crossing exists because $\mathcal G''/2=1+(6\alpha-2)y-8\alpha y^2$ and $y$ decreases from one to zero. Nonnegative $\Omega$ on both sides forces $f(p_0)=0$ and $f\le0$ on $[p_b,p_0]$. If also $c_T^2\ge0$ on that interval then $(\sqrt p\,f)'=(f+2pf')/(2\sqrt p)\le0$ throughout its interior. A nonpositive nonincreasing function ending at zero vanishes identically. Thus for this branch, maintaining both weak inequalities up to the sign crossing requires degeneracy on an interval. This statement does not classify all branches of (3).

The weak inequalities are achievable. Choose $f=0$ for $p\le p_0$ and $f=\exp[-p_0/(p-p_0)]$ for $p>p_0$. It is smooth, tends to one, and is increasing on the latter interval. Both signs are then nonnegative along this orbit, at the cost just described. Alternatively a smooth $f=-1$ on a neighborhood of the bounce, interpolated to one later, gives strictly positive $\Omega$ and $c_T^2$ locally. It cannot maintain both inequalities globally. Neither construction proves a well-posed evolution at a degenerate point or positivity of kinetic energies.

## Relation to prior results

[Cailleteau, Linsefors and Barrau](https://arxiv.org/pdf/1307.5238) treated the joint sine model with a free scale, including the possibility of tuning away a negative phase. [De Sousa, Barrau and Martineau](https://arxiv.org/abs/2409.06441) treated generalized holonomies and perturbative counterterms, and [their later work](https://arxiv.org/abs/2506.14308) considers extended functional dependence. Here the coefficient equations use arbitrary background functions and (8)–(11) exhibit a joint generalized profile and inverse factor with no sine restriction. The calculation is at effective quadratic order. It does not supply a full loop quantization or a claim about evolution beyond this truncation.
