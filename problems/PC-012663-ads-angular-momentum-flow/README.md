# PC-12663 | The extremal Kerr–AdS bound from a curvature condition on expanding spheres

We prove the **conserved-energy** conjecture for a class of two-ended data, without solving a Jang system. One sufficient set of conditions is a smooth flow as specified below, Gaussian curvature on every area-normalized leaf at least $1/3$, and $`|J|\ge(2\sqrt2/3)\ell^2`$. A second criterion works at **all** angular momenta and uses just one weighted integral of axial orbit sizes. Neither the flow nor the size control is asserted for general data.

The approach builds on [general-horizon flow estimates](https://arxiv.org/abs/gr-qc/0201024) and [Anglada's size estimates](https://arxiv.org/abs/1708.04646) and [horizon extension](https://arxiv.org/abs/1810.11321). Here the negative cosmological constant, comparison at the optimal area, and a curvature estimate give explicit regimes for the sharp extremal target of PC-12663. For the proposed comparison see [Cha–Khuri, §7 and Appendix B](https://arxiv.org/pdf/1707.09398).

## Assumptions and estimate

In addition to the hypotheses of the question assume an axisymmetric spherical foliation separating the ends on the designated exterior, in orthogonal coordinates

$$
 g=u^2 dr^2+r^2 h(r),\qquad \partial_r dA_h=0,\qquad \int dA_h=4\pi,\qquad r_0<r<\infty .
$$

This is smooth inverse mean curvature flow in area radius. Use $\langle\cdot\rangle$ for the normalized integral. Set $`\nu=u^{-1}\partial_r`$, $`H=2/(ru)`$, $`p=\operatorname{tr}_{S_r}k`$, $\alpha=p/H$, $G=u^{-2}-r^2p^2/4$. Assume $`|\alpha|<1`$ and $\alpha$ constant on each sphere, $\langle G\rangle\to0$ at $`r_0>0`$, and

$$
 m_H(r)=\frac r2(1+r^2/\ell^2-\langle G\rangle)\longrightarrow m .
$$

The first endpoint condition allows a limiting throat. The energy limit is a real assumption in view of [Neves](https://arxiv.org/abs/0711.4335), satisfied for instance by a round end with $`u^{-2}=1+r^2/\ell^2-2m/r+o(1/r)`$ and $`p=o(r^{-3/2})`$ with standard differentiated decay. No maximal slicing condition is imposed.

For the $`2\pi`$-periodic axial generator define

$$
 C(r)=\tfrac32\langle |\eta|_h^2\rangle,\qquad
 B_0=3r_0^3\int_{r_0}^\infty\frac{dr}{r^4 C(r)},\qquad
 f(r)=\frac r2(1+r^2/\ell^2).
$$

Then

$$
 m\ \ge\ f(r_0)+ B_0 J^2/r_0^3. \tag{1}
$$

Here is the constraint calculation. Use $`8\pi j=\operatorname{div}(k-(\operatorname{tr}k)g)`$, $`z=k(\nu,\nu)`$, $`\tau=k(\nu,\cdot)|_{TS}`$, $L=D\log u$, and let $\chi,\Pi$ be the traceless parts of the second form of the leaf and of $`k|_{TS}`$. Use the physical metric for those two tensors and $h$ for the one-forms and angular derivatives. The mean curvature variation combined with Gauss, the scalar constraint and the normal momentum constraint give, respectively,

$$
\begin{aligned}
 (ru^{-2})'&=\mathcal K_h-u^{-1}\Delta_hu-\tfrac{r^2}2(R_g+|\chi|^2),\\
 R_g/2&=-3/\ell^2+8\pi\mu-zp-p^2/4+r^{-2}|\tau|^2+|\Pi|^2/2,\\
 8\pi j_\nu&=-\nu p+H(z-p/2)-\chi:\Pi+
 r^{-2}(\operatorname{div}_h\tau+2\tau\cdot L).
\end{aligned}
$$

In the first identity use $`\partial_rH=-\Delta_{S_r}u-u(|{\rm II}|^2+\operatorname{Ric}(\nu,\nu))`$. The acceleration in the last one is $`-\nabla_{S_r}\log u`$. Subtract $`(r^3p^2/4)'`$ in the first line and eliminate $z$. Gauss–Bonnet and integration by parts, using $D\alpha=0$, give

$$
2m_H'=\left\langle 8\pi r^2(\mu-\alpha j_\nu)
+\frac{r^2}2(|\chi|^2+|\Pi|^2-2\alpha\chi:\Pi)
+|L|^2+|\tau|^2+2\alpha L\cdot\tau\right\rangle .
$$

The first two terms are nonnegative. Since $`L(\eta)=0`$, completing the square on the meridional component leaves at least $`\tau(\eta)^2/|\eta|_h^2`$ in the angular terms. The poles have measure zero. The momentum equation contracted against the Killing field conserves $`J=(r^2/2)\langle\tau(\eta)\rangle`$ because $`j(\eta)=0`$. Cauchy–Schwarz now gives $`m_H'\ge3J^2/(r^4 C(r))`$. Integration proves (1).

## Comparison with extremality

The physical Kerr–AdS energy at a horizon of area $4\pi r^2$ satisfies

$$
 F_J(r)^2=f(r)^2+(1+r^2/\ell^2)J^2/r^2,\qquad
 m_{\rm ext}(J)=\min_{r>0} F_J(r) .
$$

Indeed if $t$ is the Boyer–Lindquist radius then $`r^2=(t^2+a^2)/\Xi`$, $`2mt=r^2(1+r^2/\ell^2)`$ by the horizon equation, and $a=J/m$. These give the formula. Conversely $`m=F_J(r)`$ has $`|a|<\ell`$ and $`t=f(r)/m>0`$ and reverses these identities. At the unique minimum ($`4J^2=r^4(1+r^2/\ell^2)(1+3r^2/\ell^2)`$), $m'=a'=0$, $`t'=f'/m>0`$, so differentiating the horizon equation gives a double root. Strict convexity of $`\Delta(t)`$ on $`t>0`$ and divergence of $`F_J`$ at both ends for $J\ne0$ complete the identification.

Writing $`x(r)=J^2/[r^4(1+r^2/\ell^2)]`$, we have $`F_J=f\sqrt{1+4x}`$. Thus

$$
 B_0\ge\frac{2}{1+\sqrt{1+4x(r_0)}}
 \quad\Longrightarrow\quad m\ge F_J(r_0)\ge m_{\rm ext}(J). \tag{2}
$$

In particular $C\le1$ suffices at every spin. The criterion allows larger orbit sizes.

For a curvature-only test suppose $`\mathcal K_h\ge\kappa`$, $0\le\kappa\le1$. In area coordinates $`-1<v<1`$ and a shifted azimuth, $h=dv^2/P+P\,d\varphi^2$, since the orthogonal quotient is an interval. Smooth poles give $`P(\pm1)=0`$, $`P'(\pm1)=\mp2`$. The curvature is $-P''/2$. The concave function $`P-\kappa(1-v^2)`$ lies below both endpoint tangents. Hence

$$
 P\le\kappa(1-v^2)+2(1-\kappa)(1-|v|),\qquad
 C\le (3-\kappa)/2.
$$

Set $`B=2/(3-\kappa)`$. Now **minimize the lower bound first**. The function $`f(r)+BJ^2/r^3`$ has unique minimum at $`r_*`$ with $`r_*^4(1+3z)=6BJ^2`$, $`z=r_*^2/\ell^2`$. At that point the comparison with $`F_J(r_*)`$ requires just

$$
 x(r_*)=\frac{1+3z}{6B(1+z)}\ge\frac{1-B}{B^2}
 \quad\Longleftrightarrow\quad (9B-6)z\ge6-7B .
$$

This proves the claim for $\kappa=1/3$ and $J^2\ge8\ell^4/9$. It also proves the result for every spin if $\kappa\ge2/3$, since then $B\ge6/7$. This step does not require (2) at the actual inner radius.

## Nonempty rotating examples

Fix any nonzero $J$. Use round $h$, $`u^{-2}=1+r^2/\ell^2-2M(r)/r`$, $`M(r_0)=f(r_0)`$, $M'=cJ^2/r^4$ with $`c>9/2`$. In proper radial distance $s$ take only the mixed components $`k_{sA}dx^A=3J\sin^2\theta\,d\varphi/r^2`$. For sufficiently large $`r_0`$, $`(f-M)'>0`$ from the neck onwards. The simple zero allows smooth even reflection of $`r(s)`$ at $s=0$, using the same smooth tensor formula in signed $s$ across it. This gives two ends on $\mathbb R\times S^2$.

The divergence vanishes by angular divergence freedom and $`\partial_s(r^2 k_{sA})=0`$. The angular momentum is $J$ at the chosen end, and

$$
16\pi\mu=4M'/r^2-18J^2\sin^2\theta/r^6>0.
$$

Thus small smooth compactly supported axisymmetric annular perturbations preserve strict DEC there. In particular adding $`b(r)g`$ with small $C^1$ norm gives nonmaximal examples with leafwise constant $\alpha$ and $`j(\eta)=0`$. Nonround examples can instead use $`P=(1-v^2)+b(r)(1-v^2)^2`$ with small $C^2$ norm, keeping the mixed tensor and setting the other components to zero. The area form is unchanged, and the axial flux density $`r^2 k_{s\varphi}`$ stays constant along the flow. Hence the axial momentum constraint remains source free. These examples test the hypotheses without assuming that Kerr–AdS itself admits the chosen foliation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
