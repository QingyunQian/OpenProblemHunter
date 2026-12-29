# PC-15085 · A longitudinal moment criterion for the separated symmetric WW contribution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15085) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11295#issuecomment-8162271480) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-015085-ww-gluon-h1lperp-subeikonal)

## Correction of the operator argument

I withdraw the allegation of an error in the cyclicity argument of [Kovchegov and Li](https://arxiv.org/abs/2504.12979) and my old assertion of a nonzero symmetric imaginary first-moment operator. At equal light-front time and distinct transverse positions the separation has square $-|\mathbf r|^2$ independently of the two longitudinal coordinates. In the gauge and boundary prescription with the transverse connector removed, microcausality allows the entries of the two line factors to commute across lines. For such matrices $\mathrm{tr}(AB)=\sum_{ab}A_{ab}B_{ba}=\mathrm{tr}(BA)$, without permuting anything within either ordered line. Placing them across a cut does not overturn spacelike commutation. For the Hermitian field-strength insertions parallel transported to a common end, conjugation and this exchange give a real trace away from coincidence. Rotation through $\pi$ leaves the longitudinally polarized target unchanged and both transverse indices together even. Thus the transverse Fourier transform of the symmetric moment has no imaginary part. In particular $\Im W_{01}^{(ij)}=0$ for the separated contribution. Distributions supported at transverse coincidence require separate subtraction and give momentum polynomials before tensor projection.

## What regularity suffices?

Work at fixed nonzero transverse momentum after a symmetric traceless projection, impact integration and subtraction of contacts. Assume a fixed regulator respecting the symmetries above and a kernel independent of the Fourier variable. Write $z=P^+(\xi^--\zeta^-)$ and absorb constant factors into the projected longitudinal distribution $f$. In this sector exchanging the two Hermitian insertions and rotating sends $z$ to $-z$, so $f$ is real and even. Subtract its zero-frequency numerator, isolating the candidate constant after the overall $1/x$:
$$
H(x)=\frac1x\int_{\mathbb R}(\cos(xz)-1) f(z)\,dz.
$$
This difference does not decide a possible leading $1/x$ term. Assume local integrability and $\int |z|\,|f(z)|dz<\infty$. Since $|1-\cos u|\le\min(2,u^2/2)\le |u|$, dominated convergence gives $H(x)=o(1)$. A finite absolute $(1+\delta)$ moment, $0<\delta\le1$, gives $|H(x)|\le 2|x|^\delta \int |z|^{1+\delta}|f(z)|dz$. With a family of regulators, bounded first moments and uniformly vanishing weighted tails suffice for uniform $o(1)$ by splitting at fixed $|z|=R$.

## A sharp borderline and an order-of-limits check

Suppose instead $f(z)=C/z^2+o(|z|^{-2})$ at both ends. The bounded central part contributes $O(x)$ for $x>0$. Rescale the remainder by $u=xz$. For $|z|$ beyond a fixed large cutoff its rescaled integrand is dominated by a constant times $\min(2,u^2/2)/u^2$. Hence
$$
\lim_{x\downarrow0}H(x)=2C\int_0^\infty\frac{\cos u-1}{u^2}\,du=-\pi C.
$$
Integration by parts gives the Dirichlet integral, evaluated by damping $\sin u/u$ by $e^{-\epsilon u}$, giving $\arctan(1/\epsilon)$ and then taking $\epsilon\downarrow0$. Any fixed finite support instead gives a zero limit. The even function $\mathbf1_{|z|\ge1}/z^2$ illustrates why the formal linear coefficient alone cannot control a nonuniform Fourier limit. Its integral can be canceled by a compact even subtraction without altering the result.

This is a sufficient-condition and obstruction calculation. No QCD tail of this form has been derived. I withdraw the old diagrammatic counterexample, the unaudited amplitudes and weights, and the spectator-model inference. The fixed fraction 0.40 omits the fraction integral, and growth with mesh refinement and a large tensor residual do not support a finite or logarithmic asymptotic.

## Scope of the conclusion

This establishes the regular Fourier-limit criterion and an analytic borderline example. Whether the renormalized QCD correlator satisfies it, including possible rapidity dependence and contact terms, remains open.

[Sources and reproduction](README.md)
