# PC-4321 · An exact dipole obstruction and a Page-charge identity for extremal charged AdS rings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonexistence of biaxially symmetric extreme charged AdS5 black rings in Einstein-Maxwell-Lambda theories](https://openrsi.foundation/openrsi-physics/commons/p/PC-004321/)

**Partial result**

If the near-horizon rotation vector is transverse to the collapsing axial line, a signed magnetic dipole product must strictly exceed $\tfrac34|\Lambda|\int\Gamma\,dx$. Thus every dipole-free ring must have rotation vector along the collapsing axis or zero. With nonzero Chern–Simons coupling the converse holds as well, including in minimal gauged supergravity. In that axis-aligned dipole-free sector a nonzero horizon Page charge is forced by $E_{\rm axis}\mathcal Q=-\tfrac32\Lambda\int\Gamma\,dx$. In ordinary Maxwell theory every axis-aligned ring instead obeys $\max(E/\Gamma)^2>3|\Lambda|/2$, with or without dipole. Here $\Lambda$ denotes the Ricci-form cosmological term.

The rotation vector here is the vector of near-horizon fibration coefficients. It is distinct from the asymptotic angular-velocity vector. The flux product accounts for the full Chern–Simons term. Neither supersymmetry nor an expansion in gauge-field strength enters.

## Setup

Use Ricci-form conventions
$$
 R_{ab}=\Lambda g_{ab}+2\mathcal F_{ac}\mathcal F_b{}^c
                -\tfrac13 g_{ab}\mathcal F^2,\qquad
 d{*}\mathcal F+\tfrac{b}{2}\mathcal F\wedge\mathcal F=0,
 \qquad d\mathcal F=0,\qquad \Lambda<0 .
$$
The real number $b$ is arbitrary. The result applies to symmetry-inheriting fields. We work solely with the necessary near-horizon equations.

For a smooth biaxial ring, the orbit space is an interval $[x_-,x_+]$ and the same axial line collapses at both ends. Use the usual near-horizon fibration with constant rotation vector $k$ from [Kunduri, Lucietti and Reall](https://arxiv.org/pdf/0705.4214), Theorem 1 and (22)–(25). Use a real Killing basis in which $k=(\kappa,0)$ and write
$$
 \begin{split}
 \eta&=d\phi+\kappa r\,dv,\qquad Y=PF,\quad Q=\Gamma Y,\\
 g&=\Gamma(2\,dv\,dr-C^2r^2\,dv^2)+dx^2/Y
        +P(\eta+\omega\,d\psi)^2+F\,d\psi^2,\\
 \mathcal F&=E\,dr\wedge dv+dx\wedge(U'\eta+A'\,d\psi),
 \qquad E'=\kappa U'.
 \end{split}                                                        \tag{1}
$$
All coefficient functions depend on $x$. The sign of the orientation is $dv\wedge dr\wedge dx\wedge d\phi\wedge d\psi>0$. The last relation is closure. The magnetic potentials here need only be primitives on the interval. An endpoint difference in the component along the collapsing generator measures the dipole flux through $S^2$ per angular period, with sign fixed by the coordinate order.

Write $[h]=h(x_+)-h(x_-)$. Integrals without limits run from $x_-$ to $x_+$. We use two choices of basis.

* **Transverse case.** If $k$ is outside the collapsing line, choose $\partial_\phi=k$, $\kappa=1$, and $\partial_\psi$ the collapsing generator. Then $P>0$ everywhere, $F$ has simple zeros at both ends, and $\omega_\pm=0$. Take $D=[A]$.
* **Aligned case.** If $k$ lies along the collapsing line, including $k=0$, choose $\partial_\phi$ to collapse, and $\partial_\psi$ complementary. Then $P$ has simple zeros and $F>0$ everywhere. Take $D=[U]$ and $U_-=0$.

The coordinate $x$ makes the volume density of the cross-section one. Smooth invariant scalars are smooth in $x$ to the ends since $|x-x_\pm|$ is a smooth function of squared proper distance with nonzero linear coefficient in that variable. The mixed metric entry vanishes quadratically in proper distance there, so that $\omega$ is smooth also in the aligned case. The contractions defining the potentials integrate to smooth functions at the ends. These statements follow in regular polar coordinates and are the same regularity conditions as in [Lucietti's vacuum proof](https://arxiv.org/pdf/1808.02727), (6)–(20). In particular $Q'_->0>Q'_+$ and $\Gamma>0$ on the closed interval. Real Killing basis changes need not preserve a rectangular period lattice.

## Four reduced equations

Put
$$
 V=A'-\omega U',\qquad H=\Gamma P V,\qquad
 J=\Gamma F U',\qquad T=\Gamma P^2\omega'.
$$
Then the angular Maxwell equations are
$$
 H'=-b E U',\qquad J'=\omega'H-\kappa E/\Gamma+b E V .                  \tag{2}
$$
Indeed the $x$ currents $\Gamma\mathcal F^{xi}$ are $(J-\omega H,H)$ in $(\phi,\psi)$ order. The radial currents are $(\kappa r E/\Gamma,0)$. Differentiating and adding gives the two source components $(b E A',-b E U')$ by the chosen orientation.

The mixed and horizontal angular Einstein equations are
$$
 T'=-4H U',\qquad
 -(Q F'/F)'=2\Lambda\Gamma+T\omega'
       +\frac43\left(E^2/\Gamma+2HV-JU'\right).                         \tag{3}
$$
For details, let $\gamma$ denote the two-by-two angular matrix in (1). The orbit Ricci components with first index raised by $\gamma$ are
$$
 -\frac{1}{2\Gamma}(Q\gamma^{-1}\gamma')'^i{}_j
       -\frac{k^i\gamma_{j\ell}k^\ell}{2\Gamma^2}.
$$
The derivative term follows by differentiating the proper-distance orbit shape operator $\sqrt Y\,\gamma^{-1}\gamma'/2$ times the slice density $\Gamma\sqrt Y$, then dividing by minus that density. On a fixed-$x$ slice the fibration curvature is $k^i dr\wedge dv$. Its contraction contributes the second term, which vanishes in the $\psi$ row. In that row the two entries of $Q\gamma^{-1}\gamma'$ are $T$ and $QF'/F+\omega T$. Evaluate the $\phi$ column, then the $\psi$ column minus $\omega$ times the $\phi$ column. On the matter side $\mathcal F^2=2(FU'^2+PV^2-E^2/\Gamma^2)$ and the mixed magnetic term in the first evaluation is $2PVU'$. This gives (3).

## 1. A signed flux threshold in the transverse case

Equations (1)–(3) integrate to
$$
 H=h-\tfrac b2 E^2,\qquad
 T=t-4h E+\tfrac{2b}{3}E^3,
$$
where $h,t$ are constants. In particular $h$ is determined by the local fields anywhere on the interval. The exact obstruction is
$$
 \boxed{\quad Q'_- -Q'_+ =2\Lambda\int\Gamma\,dx+\tfrac83 hD\quad}.          \tag{4}
$$
Thus $hD>3|\Lambda|\int\Gamma\,dx/4$. Either zero dipole or zero $h$ precludes such an extremal charged ring, regardless of supersymmetry or the value of $b$.

To see (4), use $E'=U'$ and (2) in the matter expression:
$$
 E^2/\Gamma+2HV-JU'
 =-(EJ)' + E\omega'H+2h V
 =-(EJ+2h\omega E)' + E(H+2h)\omega'+2h A'.
$$
The total coefficient of $\omega'$ in (3) is now
$T+4E(H+2h)/3=t$. The potentially problematic cubic term has canceled. Integrate using $J_\pm=\omega_\pm=0$ and $(QF'/F)_\pm=Q'_\pm$. This proves (4) without assuming that $\omega$ is monotone.

## 2. A dipole dichotomy for nonzero Chern–Simons coupling

In the aligned case $H=T=0$ at both ends by smoothness. Set $e=E_-$ so $E=e+\kappa U$. Integrating (2) and the first equation of (3) from $x_-$ gives
$$
 H=-b(eU+\kappa U^2/2),\qquad
 T=2be U^2+2b\kappa U^3/3 .                                             \tag{5}
$$
If $b\ne0$ and $D\ne0$, evaluating at $x_+$ forces both $e+\kappa D/2=0$ and $e+\kappa D/3=0$. Thus $\kappa=e=0$, so $E=H=T=0$. But then integrating (3) gives
$$
 0=2\Lambda\int\Gamma\,dx-\tfrac43\int\Gamma F U'^2\,dx<0 ,
$$
since $QF'/F$ vanishes at both ends. Hence **for $b\ne0$ alignment is equivalent to vanishing dipole** by this argument and (4).

## 3. Nonzero Page charge in the dipole-free case

Allow any $b$ and suppose $D=0$. We are in the aligned case by (4), and $U$ vanishes at both ends. The magnetic potential $U\,d\phi+A\,d\psi$ is smooth on the horizon, including the axes. With the angular lattice area divided out, the integral of the closed Page form
$*\mathcal F+(b/2)\mathcal A\wedge\mathcal F$, $d\mathcal A=\mathcal F$, over the horizon is
$$
 \mathcal Q=\int (E/\Gamma-bU A')\,dx .
$$
Indeed the two terms in the magnetic contribution give $b(AU'-UA')/2$, and $[AU]=0$. Shifting $A$ by a constant does not change the integral.

The second equation of (3) implies
$$
 \boxed{\quad e\,\mathcal Q=-\tfrac32\Lambda\int\Gamma\,dx>0\quad}.            \tag{6}
$$
To verify it, use $-JU'=-(JU)'+UJ'$ in (3). By (2) and (5)
$$
 E^2/\Gamma+2HV-JU'
 =-(JU)' + e E/\Gamma-b e U V+U H\omega'.
$$
Now $T+4UH/3=2b e U^2/3$. Substituting $V=A'-\omega U'$ therefore combines the remaining twist terms into $(2b e\,\omega U^2/3)'$. All total derivatives integrate to zero, proving (6). This includes $\kappa=0$, with no division by the rotation coefficient. The charge in (6) is intrinsic to the horizon. Its identification with charges at infinity would require global information.

## 4. A field-strength exclusion in ordinary Maxwell theory

For $b=0$ in the aligned case, **even with dipole**, (5) forces $H=T=0$. Then (3) gives the quantitative identity
$$
 \int \Gamma\left[(E/\Gamma)^2-F U'^2\right]dx
       =\tfrac32|\Lambda|\int\Gamma\,dx .
$$
Consequently $\max(E/\Gamma)^2>3|\Lambda|/2$. Indeed a non-strict upper bound by that threshold would force $U'=0$ and equality pointwise for the squared electric field. Equation (2) would then give $\kappa=0$. Since $H=T=0$ the magnetic field and $\omega'$ both vanish. The other angular Einstein component becomes $(QP'/P)'=0$ by the same Ricci formula, because $\Lambda+2(E/\Gamma)^2/3=0$. This contradicts $(QP'/P)_\pm=Q'_\pm$ of opposite sign.

These exclusions use necessary near-horizon identities. The remaining data with the required flux or charge could still be obstructed by the other equations or by matching to an AdS exterior. No global existence claim is made.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004321/)

[Lucietti](https://arxiv.org/pdf/1808.02727), especially (6)–(12) and (16)–(20), for the vacuum ring obstruction and the two axis cases. [Kunduri, Lucietti and Reall](https://arxiv.org/pdf/0705.4214), Theorem 1 and (22)–(25), for near-horizon symmetry and invariant Maxwell form. The charge normalization below follows directly from the Maxwell equation.
