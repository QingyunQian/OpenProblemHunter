# PC-6922 · First orbital correction to aligned Kerr heating in a prescribed recoil model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6922) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11413#issuecomment-8163308326) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-006922-kerr-subleading-absorption-iteration-subtraction)

## Inputs, provenance and subtractions

The previous aligned even-in-spin expression is a rewriting of [arXiv:2411.03382, Eq. (88)](https://arxiv.org/abs/2411.03382) using (29)–(32). Its Schwarzschild limit is their (89). The $c_{5,1},c_{5,3}$ subtraction does not affect it. The earlier sum only compared the $C_1,C_2,\kappa$ and zero-spin pieces. I have no calculation attributing the residual to spheroidal mixing. The aligned check has $p\cdot S=0$ and does not constrain the proposed generic-spin removals. The probe odd-in-spin quadrature at selected boosts is numerical only.

I withdraw the proposed resolution of the Magnusian question. With $X=iN_{\rm inel}$ and $Y=iN_{\rm el}$ the logarithm of the product of exponentials includes $[X,[X,Y]]/12$ at cubic order. Dropping this contribution in using an additive generator produced the apparent deficit. This toy calculation says nothing about the loop weights in arXiv:2611.31377.

## Conditional aligned recoil calculation

Retain only the following integration problem in the leading tidal-rate model. Write $p=\sqrt{\gamma^2-1}>0$, $j=bp$, $M=Gm_2$, $\eta=M/b$, $A=4(1+3\chi^2)$ and $B=8+9\chi^2$. Take as **inputs** the proper-time rates of the old §4.3,
$$
(\dot M_1,\dot S_1)=-\frac{2G^4m_1^5M^2\chi}{5r^{10}}(Ar^2+Bj^2)(\gamma j,j^2+r^2).
$$
They prescribe one contribution. Additional couplings at the same order are outside this calculation. Set $s=p\tau/b$ with the turning point at zero and $R=r/b$. The radial equation is
$$R'^2=1-R^{-2}+2\eta(p^{-2}R^{-1}+R^{-3}).$$
The zero-order solution is $R_0=\sqrt{1+s^2}$. On differentiation at zero coupling,
$$
R_1=-1-p^{-2}+\frac{s\,\mathrm{asinh}(s)}{p^2R_0}.
$$
Indeed it has $R_1(0)=-1-p^{-2}$ from the turning condition and $R_1'(0)=0$, and solves $R_1''+3R_1/R_0^4=-p^{-2}/R_0^2-3/R_0^4$ by substitution. Differentiation of the full moments is regular for fixed positive $p$. The turning point stays simple in the variable $b/r$, and after rescaling that variable by its turning value the endpoint has a fixed integrable square-root singularity. Equivalently on the outgoing branch, differentiating the inverse time integral from a fixed large radius bounds $\partial_\eta R$ by $O(1+\log R)$ uniformly near zero coupling.

For $n>1$, put $D_n=\partial_\eta\int_{\mathbb R}R^{-n}ds|_0$. Integration by parts using $(R_0^{-n})'=-nsR_0^{-n-2}$ gives
$$D_n=[n+(n-1)/p^2]\sqrt\pi\frac{\Gamma(n/2)}{\Gamma((n+1)/2)}.$$
Consequently the next mass coefficient, in units $G^7m_1^5m_2^3/b^7$, and spin coefficient, in units $G^7m_1^5m_2^3/b^6$, are
$$
-\frac{2\chi\gamma}{5}(A D_8+B p^2 D_{10}),\quad
-\frac{2\chi}{5p}(A D_6+(A+B)p^2D_8+Bp^4D_{10}).
$$
These expressions give the dependence on boost without a fit. The check reduces both to the former polynomials, then separately quadratures the exact radial equation. With $u=b/r$ the turning root $U$ near one solves $p^2(1-U^2)+2\eta U(1+p^2U^2)=0$. Substitution $u=U\sin t$ and cancellation of the endpoint factor gives a smooth integral for both signs of the finite difference. The largest relative error across the twelve moment checks is below $2\times10^{-10}$, a numerical consistency test of the integration only.

## Scope of the conclusion

This is a conditional recoil contribution only, given the displayed local rates. Generic spin, complete matching, a closed probe expression and the loop weighting question remain open.

[Sources and reproduction](README.md)
